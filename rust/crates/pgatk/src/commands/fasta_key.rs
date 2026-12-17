//! FASTA identifier extraction shared by the VCF and ClinVar translators.
//!
//! The Python implementation used `header.split('|')[0]`, which works for
//! GENCODE transcript headers (`ENST...|ENSG...|...`). UniProt headers instead
//! start with a database tag (`sp|P12345|NAME`), where the accessions live in
//! the second field. Only those database-tagged headers take the second field;
//! every other pipe-delimited header keeps its first field.

/// Return the transcript/protein identifier for a FASTA header.
pub(crate) fn fasta_key(header: &str) -> String {
    let first = header.split_whitespace().next().unwrap_or("");
    first_field_of(first)
}

fn first_field_of(first: &str) -> String {
    let mut fields = first.split('|');
    let database = fields.next().unwrap_or("");
    if database == "sp" || database == "tr" {
        if let Some(accession) = fields.next() {
            return accession.to_string();
        }
    }
    database.to_string()
}

#[cfg(test)]
mod tests {
    use super::fasta_key;

    #[test]
    fn gencode_pipe_header_uses_first_field() {
        assert_eq!(
            fasta_key("ENST00000456328.2|ENSG00000290825.1|DDX11L1-202|lncRNA|"),
            "ENST00000456328.2"
        );
    }

    #[test]
    fn uniprot_headers_use_the_accession_field() {
        assert_eq!(fasta_key("sp|P12345|TEST_HUMAN"), "P12345");
        assert_eq!(fasta_key("tr|Q8N123|TEST_HUMAN"), "Q8N123");
    }

    #[test]
    fn plain_and_described_headers_keep_the_first_token() {
        assert_eq!(
            fasta_key("ENST00000456328.2 description"),
            "ENST00000456328.2"
        );
        assert_eq!(fasta_key("ENST00000456328"), "ENST00000456328");
    }
}
