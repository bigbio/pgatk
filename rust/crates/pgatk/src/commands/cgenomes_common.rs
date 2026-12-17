use std::path::Path;

use anyhow::Result;
use pgatk_core::fasta::open_text;
use pgatk_core::translate::translate;

pub fn read_latin1(path: &Path) -> Result<String> {
    let mut reader = open_text(path)?;
    let mut bytes = Vec::new();
    std::io::Read::read_to_end(&mut reader, &mut bytes)?;
    Ok(bytes.into_iter().map(|b| b as char).collect())
}

/// Python `Path.with_suffix('')`: drop the final extension.
pub fn with_suffix_empty(path: &str) -> String {
    let p = Path::new(path);
    let Some(name) = p.file_name().and_then(|s| s.to_str()) else {
        return path.to_string();
    };
    let stem = match name.rfind('.') {
        Some(i) if i > 0 => &name[..i],
        _ => name,
    };
    match p.parent() {
        Some(parent) if !parent.as_os_str().is_empty() => {
            parent.join(stem).to_string_lossy().into_owned()
        }
        _ => stem.to_string(),
    }
}

/// Python `re.sub('[^a-zA-Z]', '', text)`.
pub fn keep_ascii_letters(text: &str) -> String {
    text.chars().filter(|c| c.is_ascii_alphabetic()).collect()
}

/// Biopython `protein_letters_3to1` lookup used by `_three_to_one`.
fn three_letter(letter: &str) -> Option<char> {
    Some(match letter {
        "Ala" => 'A',
        "Arg" => 'R',
        "Asn" => 'N',
        "Asp" => 'D',
        "Cys" => 'C',
        "Gln" => 'Q',
        "Glu" => 'E',
        "Gly" => 'G',
        "His" => 'H',
        "Ile" => 'I',
        "Leu" => 'L',
        "Lys" => 'K',
        "Met" => 'M',
        "Phe" => 'F',
        "Pro" => 'P',
        "Ser" => 'S',
        "Thr" => 'T',
        "Trp" => 'W',
        "Tyr" => 'Y',
        "Val" => 'V',
        _ => return None,
    })
}

/// Port of `CancerGenomesService._three_to_one`.
pub fn three_to_one(aa_str: &str) -> String {
    if aa_str.len() >= 3 && aa_str.chars().any(|c| c.is_lowercase()) {
        let chars: Vec<char> = aa_str.chars().collect();
        let mut out = String::new();
        let mut i = 0;
        while i < chars.len() {
            let end = (i + 3).min(chars.len());
            let triplet: String = chars[i..end].iter().collect();
            let mut title: String = triplet.to_lowercase();
            if let Some(first) = title.chars().next() {
                let upper: String = first.to_uppercase().collect();
                title = format!("{upper}{}", &title[first.len_utf8()..]);
            }
            match three_letter(&title) {
                Some(c) => out.push(c),
                None => return aa_str.to_string(),
            }
            i += 3;
        }
        return out;
    }
    aa_str.to_string()
}

pub fn slice_py(s: &[u8], start: i64, stop: i64) -> Vec<u8> {
    let len = s.len();
    let norm = |i: i64| -> usize {
        if i < 0 {
            (len as i64 + i).max(0) as usize
        } else {
            i.min(len as i64) as usize
        }
    };
    let a = norm(start);
    let b = norm(stop);
    if a >= b {
        Vec::new()
    } else {
        s[a..b].to_vec()
    }
}

fn ascii_upper_letters(text: &str) -> String {
    text.chars().filter(|c| c.is_ascii_uppercase()).collect()
}

pub fn digit_runs(text: &str) -> Vec<i64> {
    let mut out = Vec::new();
    let mut current = String::new();
    for c in text.chars() {
        if c.is_ascii_digit() {
            current.push(c);
        } else if !current.is_empty() {
            if let Ok(v) = current.parse() {
                out.push(v);
            }
            current.clear();
        }
    }
    if !current.is_empty() {
        if let Ok(v) = current.parse() {
            out.push(v);
        }
    }
    out
}

fn translate1(seq: &[u8]) -> Result<String> {
    Ok(translate(seq, 1, false)?)
}

/// Port of `CancerGenomesService.get_mut_pro_seq`.
///
/// `Ok(None)` means REF mismatch; `Ok(Some(""))` means unsupported.
pub fn get_mut_pro_seq(
    dna_mut: Option<&str>,
    aa_mut: Option<&str>,
    mutation_type: &str,
    seq: &[u8],
) -> Result<Option<String>> {
    let leading = seq.iter().take_while(|&&b| b == b'N' || b == b'n').count();
    let seq = &seq[leading..];

    let dna_branch = dna_mut.is_some()
        && !dna_mut.unwrap().contains('?')
        && aa_mut.is_some()
        && aa_mut.unwrap() != "p.?";

    if dna_branch {
        let dna_mut = dna_mut.unwrap();
        let positions = digit_runs(dna_mut);
        if dna_mut.contains('>') && positions.len() == 1 {
            let mut it = dna_mut.splitn(2, '>');
            let left = it.next().unwrap_or("");
            let right = it.next().unwrap_or("");
            let ref_dna = ascii_upper_letters(left);
            let mut_dna = ascii_upper_letters(right);
            let index = positions[0] - 1;
            if index < 0 || index as usize >= seq.len() {
                return Ok(None);
            }
            let actual = (seq[index as usize] as char).to_ascii_uppercase();
            if ref_dna == actual.to_string()
                && mut_dna.len() == 1
                && matches!(mut_dna.as_bytes()[0], b'A' | b'T' | b'C' | b'G')
            {
                let mut mutated = seq.to_vec();
                mutated[index as usize] = mut_dna.as_bytes()[0];
                return Ok(Some(translate1(&mutated)?));
            }
            return Ok(None);
        } else if dna_mut.contains("delins") {
            let mut parts = dna_mut.splitn(2, "delins");
            let coord_part = parts.next().unwrap_or("");
            let insert_dna = parts.next().unwrap_or("").to_uppercase();
            let coord_bytes = coord_part.as_bytes();
            let has_intronic_or_utr = coord_bytes
                .windows(2)
                .any(|w| w[0].is_ascii_digit() && (w[1] == b'+' || w[1] == b'-'))
                || coord_part.contains('*')
                || coord_bytes
                    .windows(2)
                    .any(|w| w[0] == b'-' && w[1].is_ascii_digit());
            if has_intronic_or_utr {
                return Ok(Some(String::new()));
            }
            if !insert_dna.chars().all(|c| c.is_alphabetic()) {
                return Ok(Some(String::new()));
            }
            if positions.len() >= 2 {
                let start = positions[0] - 1;
                let end = positions[1];
                let mut mutated = slice_py(seq, 0, start);
                mutated.extend_from_slice(insert_dna.as_bytes());
                mutated.extend_from_slice(&slice_py(seq, end, seq.len() as i64));
                return Ok(Some(translate1(&mutated)?));
            } else if positions.len() == 1 {
                let idx = positions[0] - 1;
                let mut mutated = slice_py(seq, 0, idx);
                mutated.extend_from_slice(insert_dna.as_bytes());
                mutated.extend_from_slice(&slice_py(seq, idx + 1, seq.len() as i64));
                return Ok(Some(translate1(&mutated)?));
            }
        } else if dna_mut.contains("ins") {
            if let Some(i) = dna_mut.find("ins") {
                let insert_dna = &dna_mut[i + 3..];
                if insert_dna.chars().all(|c| c.is_alphabetic()) && !positions.is_empty() {
                    let idx = positions[0];
                    let mut mutated = slice_py(seq, 0, idx);
                    mutated.extend_from_slice(insert_dna.as_bytes());
                    mutated.extend_from_slice(&slice_py(seq, idx, seq.len() as i64));
                    return Ok(Some(translate1(&mutated)?));
                }
            }
        } else if dna_mut.contains("dup") {
            if positions.len() == 2 {
                let start = positions[0] - 1;
                let end = positions[1];
                let dup_seq = slice_py(seq, start, end);
                let mut mutated = slice_py(seq, 0, end);
                mutated.extend_from_slice(&dup_seq);
                mutated.extend_from_slice(&slice_py(seq, end, seq.len() as i64));
                return Ok(Some(translate1(&mutated)?));
            } else if positions.len() == 1 {
                let pos = positions[0];
                let dup_seq = slice_py(seq, pos - 1, pos);
                let mut mutated = slice_py(seq, 0, pos);
                mutated.extend_from_slice(&dup_seq);
                mutated.extend_from_slice(&slice_py(seq, pos, seq.len() as i64));
                return Ok(Some(translate1(&mutated)?));
            }
        } else if dna_mut.contains("del") {
            if positions.len() == 2 {
                let start = positions[0] - 1;
                let end = positions[1];
                let mut mutated = slice_py(seq, 0, start);
                mutated.extend_from_slice(&slice_py(seq, end, seq.len() as i64));
                return Ok(Some(translate1(&mutated)?));
            } else if positions.len() == 1 {
                let idx = positions[0] - 1;
                let mut mutated = slice_py(seq, 0, idx);
                mutated.extend_from_slice(&slice_py(seq, idx + 1, seq.len() as i64));
                return Ok(Some(translate1(&mutated)?));
            }
        }
        return Ok(Some(String::new()));
    }

    // Protein-level branch.
    let Some(aa_mut) = aa_mut else {
        return Ok(Some(String::new()));
    };
    if aa_mut.contains('?') {
        return Ok(Some(String::new()));
    }
    let positions = digit_runs(aa_mut);
    let protein_seq = translate1(seq)?;
    let protein = protein_seq.as_bytes();

    if mutation_type.contains("Missense") || mutation_type.contains("missense_variant") {
        // re.sub(r'^p\..*\d+', '', aa_mut): strip through the last digit.
        let suffix = match aa_mut.rfind(|c: char| c.is_ascii_digit()) {
            Some(i) => &aa_mut[i + 1..],
            None => aa_mut,
        };
        let mut_aa = three_to_one(suffix);
        if mut_aa.chars().count() != 1 || !mut_aa.chars().all(|c| c.is_alphabetic()) {
            return Ok(Some(String::new()));
        }
        let index = positions.first().copied().unwrap_or(1) - 1;
        let mut mutated = slice_py(protein, 0, index);
        mutated.extend_from_slice(mut_aa.as_bytes());
        mutated.extend_from_slice(&slice_py(protein, index + 1, protein.len() as i64));
        return Ok(Some(String::from_utf8_lossy(&mutated).into_owned()));
    }
    if mutation_type.contains("Nonsense") || mutation_type.contains("stop_gained") {
        let index = positions.first().copied().unwrap_or(1) - 1;
        return Ok(Some(
            String::from_utf8_lossy(&slice_py(protein, 0, index)).into_owned(),
        ));
    }
    if mutation_type.contains("Insertion - In frame") || mutation_type.contains("inframe_insertion")
    {
        if aa_mut.contains("dup") {
            let dup_start = positions.first().copied().unwrap_or(1) - 1;
            let dup_end = *positions.last().unwrap_or(&dup_start);
            let dup_aa = slice_py(protein, dup_start, dup_end);
            let mut mutated = slice_py(protein, 0, dup_end);
            mutated.extend_from_slice(&dup_aa);
            mutated.extend_from_slice(&slice_py(protein, dup_end, protein.len() as i64));
            return Ok(Some(String::from_utf8_lossy(&mutated).into_owned()));
        }
        let Some(i) = aa_mut.find("ins") else {
            return Ok(Some(String::new()));
        };
        let insert_aa = three_to_one(&aa_mut[i + 3..]);
        if insert_aa.chars().all(|c| c.is_alphabetic()) {
            let idx = positions.first().copied().unwrap_or(1);
            let mut mutated = slice_py(protein, 0, idx);
            mutated.extend_from_slice(insert_aa.as_bytes());
            mutated.extend_from_slice(&slice_py(protein, idx, protein.len() as i64));
            return Ok(Some(String::from_utf8_lossy(&mutated).into_owned()));
        }
        return Ok(Some(String::new()));
    }
    if mutation_type.contains("Deletion - In frame") || mutation_type.contains("inframe_deletion") {
        if positions.len() == 2 {
            let start = positions[0] - 1;
            let end = positions[1];
            let mut mutated = slice_py(protein, 0, start);
            mutated.extend_from_slice(&slice_py(protein, end, protein.len() as i64));
            return Ok(Some(String::from_utf8_lossy(&mutated).into_owned()));
        } else if positions.len() == 1 {
            let start = positions[0] - 1;
            let mut mutated = slice_py(protein, 0, start);
            mutated.extend_from_slice(&slice_py(protein, start + 1, protein.len() as i64));
            return Ok(Some(String::from_utf8_lossy(&mutated).into_owned()));
        }
        return Ok(Some(String::new()));
    }
    if (mutation_type.contains("Complex") || mutation_type.contains("protein_altering_variant"))
        && !mutation_type.contains("frameshift")
    {
        let Some(i) = aa_mut.find('>') else {
            return Ok(Some(String::new()));
        };
        let mut_aa_raw = &aa_mut[i + 1..];
        let mut mut_aa = three_to_one(&mut_aa_raw.replace('*', ""));
        if mut_aa_raw.contains('*') {
            mut_aa.push('*');
        }
        if !mut_aa.replace('*', "").chars().all(|c| c.is_alphabetic()) {
            return Ok(Some(String::new()));
        }
        let p0 = positions.first().copied().unwrap_or(1);
        let p1 = positions.get(1).copied().unwrap_or(p0);
        if mutation_type.contains("deletion") {
            let mut mutated = slice_py(protein, 0, p0 - 1);
            mutated.extend_from_slice(mut_aa.as_bytes());
            mutated.extend_from_slice(&slice_py(protein, p1, protein.len() as i64));
            return Ok(Some(String::from_utf8_lossy(&mutated).into_owned()));
        }
        if mutation_type.contains("insertion") {
            let mut mutated = slice_py(protein, 0, p0);
            mutated.extend_from_slice(mut_aa.as_bytes());
            mutated.extend_from_slice(&slice_py(protein, p0, protein.len() as i64));
            return Ok(Some(String::from_utf8_lossy(&mutated).into_owned()));
        }
        if mutation_type.contains("compound substitution") {
            if !mut_aa.contains('*') {
                let mut mutated = slice_py(protein, 0, p0 - 1);
                mutated.extend_from_slice(mut_aa.as_bytes());
                mutated.extend_from_slice(&slice_py(protein, p1, protein.len() as i64));
                return Ok(Some(String::from_utf8_lossy(&mutated).into_owned()));
            }
            let mut mutated = slice_py(protein, 0, p0 - 1);
            mutated.extend_from_slice(mut_aa.replace('*', "").as_bytes());
            return Ok(Some(String::from_utf8_lossy(&mutated).into_owned()));
        }
    }
    Ok(Some(String::new()))
}
