// Generated from Biopython 1.85 Bio.Data.CodonTable (NCBI genetic code table version 4.5).
// Index order: T=0, C=1, A=2, G=3; idx = b1*16 + b2*4 + b3.

#[derive(Clone, Copy, Debug)]
pub struct CodonTable {
    pub id: u8,
    /// One-letter amino acid per codon; b'*' for stop, 0 for dual-coding handled via stops+forward.
    pub forward: [u8; 64],
    /// Bitmask of stop codons (bit = codon index).
    pub stops: u64,
}

pub static CODON_TABLES: [CodonTable; 27] = [
    CodonTable {
        id: 1,
        forward: [
            b'F', b'F', b'L', b'L', b'S', b'S', b'S', b'S', b'Y', b'Y', b'*', b'*', b'C', b'C',
            b'*', b'W', b'L', b'L', b'L', b'L', b'P', b'P', b'P', b'P', b'H', b'H', b'Q', b'Q',
            b'R', b'R', b'R', b'R', b'I', b'I', b'I', b'M', b'T', b'T', b'T', b'T', b'N', b'N',
            b'K', b'K', b'S', b'S', b'R', b'R', b'V', b'V', b'V', b'V', b'A', b'A', b'A', b'A',
            b'D', b'D', b'E', b'E', b'G', b'G', b'G', b'G',
        ],
        stops: 0x0000000000004c00,
    },
    CodonTable {
        id: 2,
        forward: [
            b'F', b'F', b'L', b'L', b'S', b'S', b'S', b'S', b'Y', b'Y', b'*', b'*', b'C', b'C',
            b'W', b'W', b'L', b'L', b'L', b'L', b'P', b'P', b'P', b'P', b'H', b'H', b'Q', b'Q',
            b'R', b'R', b'R', b'R', b'I', b'I', b'M', b'M', b'T', b'T', b'T', b'T', b'N', b'N',
            b'K', b'K', b'S', b'S', b'*', b'*', b'V', b'V', b'V', b'V', b'A', b'A', b'A', b'A',
            b'D', b'D', b'E', b'E', b'G', b'G', b'G', b'G',
        ],
        stops: 0x0000c00000000c00,
    },
    CodonTable {
        id: 3,
        forward: [
            b'F', b'F', b'L', b'L', b'S', b'S', b'S', b'S', b'Y', b'Y', b'*', b'*', b'C', b'C',
            b'W', b'W', b'T', b'T', b'T', b'T', b'P', b'P', b'P', b'P', b'H', b'H', b'Q', b'Q',
            b'R', b'R', b'R', b'R', b'I', b'I', b'M', b'M', b'T', b'T', b'T', b'T', b'N', b'N',
            b'K', b'K', b'S', b'S', b'R', b'R', b'V', b'V', b'V', b'V', b'A', b'A', b'A', b'A',
            b'D', b'D', b'E', b'E', b'G', b'G', b'G', b'G',
        ],
        stops: 0x0000000000000c00,
    },
    CodonTable {
        id: 4,
        forward: [
            b'F', b'F', b'L', b'L', b'S', b'S', b'S', b'S', b'Y', b'Y', b'*', b'*', b'C', b'C',
            b'W', b'W', b'L', b'L', b'L', b'L', b'P', b'P', b'P', b'P', b'H', b'H', b'Q', b'Q',
            b'R', b'R', b'R', b'R', b'I', b'I', b'I', b'M', b'T', b'T', b'T', b'T', b'N', b'N',
            b'K', b'K', b'S', b'S', b'R', b'R', b'V', b'V', b'V', b'V', b'A', b'A', b'A', b'A',
            b'D', b'D', b'E', b'E', b'G', b'G', b'G', b'G',
        ],
        stops: 0x0000000000000c00,
    },
    CodonTable {
        id: 5,
        forward: [
            b'F', b'F', b'L', b'L', b'S', b'S', b'S', b'S', b'Y', b'Y', b'*', b'*', b'C', b'C',
            b'W', b'W', b'L', b'L', b'L', b'L', b'P', b'P', b'P', b'P', b'H', b'H', b'Q', b'Q',
            b'R', b'R', b'R', b'R', b'I', b'I', b'M', b'M', b'T', b'T', b'T', b'T', b'N', b'N',
            b'K', b'K', b'S', b'S', b'S', b'S', b'V', b'V', b'V', b'V', b'A', b'A', b'A', b'A',
            b'D', b'D', b'E', b'E', b'G', b'G', b'G', b'G',
        ],
        stops: 0x0000000000000c00,
    },
    CodonTable {
        id: 6,
        forward: [
            b'F', b'F', b'L', b'L', b'S', b'S', b'S', b'S', b'Y', b'Y', b'Q', b'Q', b'C', b'C',
            b'*', b'W', b'L', b'L', b'L', b'L', b'P', b'P', b'P', b'P', b'H', b'H', b'Q', b'Q',
            b'R', b'R', b'R', b'R', b'I', b'I', b'I', b'M', b'T', b'T', b'T', b'T', b'N', b'N',
            b'K', b'K', b'S', b'S', b'R', b'R', b'V', b'V', b'V', b'V', b'A', b'A', b'A', b'A',
            b'D', b'D', b'E', b'E', b'G', b'G', b'G', b'G',
        ],
        stops: 0x0000000000004000,
    },
    CodonTable {
        id: 9,
        forward: [
            b'F', b'F', b'L', b'L', b'S', b'S', b'S', b'S', b'Y', b'Y', b'*', b'*', b'C', b'C',
            b'W', b'W', b'L', b'L', b'L', b'L', b'P', b'P', b'P', b'P', b'H', b'H', b'Q', b'Q',
            b'R', b'R', b'R', b'R', b'I', b'I', b'I', b'M', b'T', b'T', b'T', b'T', b'N', b'N',
            b'N', b'K', b'S', b'S', b'S', b'S', b'V', b'V', b'V', b'V', b'A', b'A', b'A', b'A',
            b'D', b'D', b'E', b'E', b'G', b'G', b'G', b'G',
        ],
        stops: 0x0000000000000c00,
    },
    CodonTable {
        id: 10,
        forward: [
            b'F', b'F', b'L', b'L', b'S', b'S', b'S', b'S', b'Y', b'Y', b'*', b'*', b'C', b'C',
            b'C', b'W', b'L', b'L', b'L', b'L', b'P', b'P', b'P', b'P', b'H', b'H', b'Q', b'Q',
            b'R', b'R', b'R', b'R', b'I', b'I', b'I', b'M', b'T', b'T', b'T', b'T', b'N', b'N',
            b'K', b'K', b'S', b'S', b'R', b'R', b'V', b'V', b'V', b'V', b'A', b'A', b'A', b'A',
            b'D', b'D', b'E', b'E', b'G', b'G', b'G', b'G',
        ],
        stops: 0x0000000000000c00,
    },
    CodonTable {
        id: 11,
        forward: [
            b'F', b'F', b'L', b'L', b'S', b'S', b'S', b'S', b'Y', b'Y', b'*', b'*', b'C', b'C',
            b'*', b'W', b'L', b'L', b'L', b'L', b'P', b'P', b'P', b'P', b'H', b'H', b'Q', b'Q',
            b'R', b'R', b'R', b'R', b'I', b'I', b'I', b'M', b'T', b'T', b'T', b'T', b'N', b'N',
            b'K', b'K', b'S', b'S', b'R', b'R', b'V', b'V', b'V', b'V', b'A', b'A', b'A', b'A',
            b'D', b'D', b'E', b'E', b'G', b'G', b'G', b'G',
        ],
        stops: 0x0000000000004c00,
    },
    CodonTable {
        id: 12,
        forward: [
            b'F', b'F', b'L', b'L', b'S', b'S', b'S', b'S', b'Y', b'Y', b'*', b'*', b'C', b'C',
            b'*', b'W', b'L', b'L', b'L', b'S', b'P', b'P', b'P', b'P', b'H', b'H', b'Q', b'Q',
            b'R', b'R', b'R', b'R', b'I', b'I', b'I', b'M', b'T', b'T', b'T', b'T', b'N', b'N',
            b'K', b'K', b'S', b'S', b'R', b'R', b'V', b'V', b'V', b'V', b'A', b'A', b'A', b'A',
            b'D', b'D', b'E', b'E', b'G', b'G', b'G', b'G',
        ],
        stops: 0x0000000000004c00,
    },
    CodonTable {
        id: 13,
        forward: [
            b'F', b'F', b'L', b'L', b'S', b'S', b'S', b'S', b'Y', b'Y', b'*', b'*', b'C', b'C',
            b'W', b'W', b'L', b'L', b'L', b'L', b'P', b'P', b'P', b'P', b'H', b'H', b'Q', b'Q',
            b'R', b'R', b'R', b'R', b'I', b'I', b'M', b'M', b'T', b'T', b'T', b'T', b'N', b'N',
            b'K', b'K', b'S', b'S', b'G', b'G', b'V', b'V', b'V', b'V', b'A', b'A', b'A', b'A',
            b'D', b'D', b'E', b'E', b'G', b'G', b'G', b'G',
        ],
        stops: 0x0000000000000c00,
    },
    CodonTable {
        id: 14,
        forward: [
            b'F', b'F', b'L', b'L', b'S', b'S', b'S', b'S', b'Y', b'Y', b'Y', b'*', b'C', b'C',
            b'W', b'W', b'L', b'L', b'L', b'L', b'P', b'P', b'P', b'P', b'H', b'H', b'Q', b'Q',
            b'R', b'R', b'R', b'R', b'I', b'I', b'I', b'M', b'T', b'T', b'T', b'T', b'N', b'N',
            b'N', b'K', b'S', b'S', b'S', b'S', b'V', b'V', b'V', b'V', b'A', b'A', b'A', b'A',
            b'D', b'D', b'E', b'E', b'G', b'G', b'G', b'G',
        ],
        stops: 0x0000000000000800,
    },
    CodonTable {
        id: 15,
        forward: [
            b'F', b'F', b'L', b'L', b'S', b'S', b'S', b'S', b'Y', b'Y', b'*', b'Q', b'C', b'C',
            b'*', b'W', b'L', b'L', b'L', b'L', b'P', b'P', b'P', b'P', b'H', b'H', b'Q', b'Q',
            b'R', b'R', b'R', b'R', b'I', b'I', b'I', b'M', b'T', b'T', b'T', b'T', b'N', b'N',
            b'K', b'K', b'S', b'S', b'R', b'R', b'V', b'V', b'V', b'V', b'A', b'A', b'A', b'A',
            b'D', b'D', b'E', b'E', b'G', b'G', b'G', b'G',
        ],
        stops: 0x0000000000004400,
    },
    CodonTable {
        id: 16,
        forward: [
            b'F', b'F', b'L', b'L', b'S', b'S', b'S', b'S', b'Y', b'Y', b'*', b'L', b'C', b'C',
            b'*', b'W', b'L', b'L', b'L', b'L', b'P', b'P', b'P', b'P', b'H', b'H', b'Q', b'Q',
            b'R', b'R', b'R', b'R', b'I', b'I', b'I', b'M', b'T', b'T', b'T', b'T', b'N', b'N',
            b'K', b'K', b'S', b'S', b'R', b'R', b'V', b'V', b'V', b'V', b'A', b'A', b'A', b'A',
            b'D', b'D', b'E', b'E', b'G', b'G', b'G', b'G',
        ],
        stops: 0x0000000000004400,
    },
    CodonTable {
        id: 21,
        forward: [
            b'F', b'F', b'L', b'L', b'S', b'S', b'S', b'S', b'Y', b'Y', b'*', b'*', b'C', b'C',
            b'W', b'W', b'L', b'L', b'L', b'L', b'P', b'P', b'P', b'P', b'H', b'H', b'Q', b'Q',
            b'R', b'R', b'R', b'R', b'I', b'I', b'M', b'M', b'T', b'T', b'T', b'T', b'N', b'N',
            b'N', b'K', b'S', b'S', b'S', b'S', b'V', b'V', b'V', b'V', b'A', b'A', b'A', b'A',
            b'D', b'D', b'E', b'E', b'G', b'G', b'G', b'G',
        ],
        stops: 0x0000000000000c00,
    },
    CodonTable {
        id: 22,
        forward: [
            b'F', b'F', b'L', b'L', b'S', b'S', b'*', b'S', b'Y', b'Y', b'*', b'L', b'C', b'C',
            b'*', b'W', b'L', b'L', b'L', b'L', b'P', b'P', b'P', b'P', b'H', b'H', b'Q', b'Q',
            b'R', b'R', b'R', b'R', b'I', b'I', b'I', b'M', b'T', b'T', b'T', b'T', b'N', b'N',
            b'K', b'K', b'S', b'S', b'R', b'R', b'V', b'V', b'V', b'V', b'A', b'A', b'A', b'A',
            b'D', b'D', b'E', b'E', b'G', b'G', b'G', b'G',
        ],
        stops: 0x0000000000004440,
    },
    CodonTable {
        id: 23,
        forward: [
            b'F', b'F', b'*', b'L', b'S', b'S', b'S', b'S', b'Y', b'Y', b'*', b'*', b'C', b'C',
            b'*', b'W', b'L', b'L', b'L', b'L', b'P', b'P', b'P', b'P', b'H', b'H', b'Q', b'Q',
            b'R', b'R', b'R', b'R', b'I', b'I', b'I', b'M', b'T', b'T', b'T', b'T', b'N', b'N',
            b'K', b'K', b'S', b'S', b'R', b'R', b'V', b'V', b'V', b'V', b'A', b'A', b'A', b'A',
            b'D', b'D', b'E', b'E', b'G', b'G', b'G', b'G',
        ],
        stops: 0x0000000000004c04,
    },
    CodonTable {
        id: 24,
        forward: [
            b'F', b'F', b'L', b'L', b'S', b'S', b'S', b'S', b'Y', b'Y', b'*', b'*', b'C', b'C',
            b'W', b'W', b'L', b'L', b'L', b'L', b'P', b'P', b'P', b'P', b'H', b'H', b'Q', b'Q',
            b'R', b'R', b'R', b'R', b'I', b'I', b'I', b'M', b'T', b'T', b'T', b'T', b'N', b'N',
            b'K', b'K', b'S', b'S', b'S', b'K', b'V', b'V', b'V', b'V', b'A', b'A', b'A', b'A',
            b'D', b'D', b'E', b'E', b'G', b'G', b'G', b'G',
        ],
        stops: 0x0000000000000c00,
    },
    CodonTable {
        id: 25,
        forward: [
            b'F', b'F', b'L', b'L', b'S', b'S', b'S', b'S', b'Y', b'Y', b'*', b'*', b'C', b'C',
            b'G', b'W', b'L', b'L', b'L', b'L', b'P', b'P', b'P', b'P', b'H', b'H', b'Q', b'Q',
            b'R', b'R', b'R', b'R', b'I', b'I', b'I', b'M', b'T', b'T', b'T', b'T', b'N', b'N',
            b'K', b'K', b'S', b'S', b'R', b'R', b'V', b'V', b'V', b'V', b'A', b'A', b'A', b'A',
            b'D', b'D', b'E', b'E', b'G', b'G', b'G', b'G',
        ],
        stops: 0x0000000000000c00,
    },
    CodonTable {
        id: 26,
        forward: [
            b'F', b'F', b'L', b'L', b'S', b'S', b'S', b'S', b'Y', b'Y', b'*', b'*', b'C', b'C',
            b'*', b'W', b'L', b'L', b'L', b'A', b'P', b'P', b'P', b'P', b'H', b'H', b'Q', b'Q',
            b'R', b'R', b'R', b'R', b'I', b'I', b'I', b'M', b'T', b'T', b'T', b'T', b'N', b'N',
            b'K', b'K', b'S', b'S', b'R', b'R', b'V', b'V', b'V', b'V', b'A', b'A', b'A', b'A',
            b'D', b'D', b'E', b'E', b'G', b'G', b'G', b'G',
        ],
        stops: 0x0000000000004c00,
    },
    CodonTable {
        id: 27,
        forward: [
            b'F', b'F', b'L', b'L', b'S', b'S', b'S', b'S', b'Y', b'Y', b'Q', b'Q', b'C', b'C',
            b'W', b'W', b'L', b'L', b'L', b'L', b'P', b'P', b'P', b'P', b'H', b'H', b'Q', b'Q',
            b'R', b'R', b'R', b'R', b'I', b'I', b'I', b'M', b'T', b'T', b'T', b'T', b'N', b'N',
            b'K', b'K', b'S', b'S', b'R', b'R', b'V', b'V', b'V', b'V', b'A', b'A', b'A', b'A',
            b'D', b'D', b'E', b'E', b'G', b'G', b'G', b'G',
        ],
        stops: 0x0000000000004000,
    },
    CodonTable {
        id: 28,
        forward: [
            b'F', b'F', b'L', b'L', b'S', b'S', b'S', b'S', b'Y', b'Y', b'Q', b'Q', b'C', b'C',
            b'W', b'W', b'L', b'L', b'L', b'L', b'P', b'P', b'P', b'P', b'H', b'H', b'Q', b'Q',
            b'R', b'R', b'R', b'R', b'I', b'I', b'I', b'M', b'T', b'T', b'T', b'T', b'N', b'N',
            b'K', b'K', b'S', b'S', b'R', b'R', b'V', b'V', b'V', b'V', b'A', b'A', b'A', b'A',
            b'D', b'D', b'E', b'E', b'G', b'G', b'G', b'G',
        ],
        stops: 0x0000000000004c00,
    },
    CodonTable {
        id: 29,
        forward: [
            b'F', b'F', b'L', b'L', b'S', b'S', b'S', b'S', b'Y', b'Y', b'Y', b'Y', b'C', b'C',
            b'*', b'W', b'L', b'L', b'L', b'L', b'P', b'P', b'P', b'P', b'H', b'H', b'Q', b'Q',
            b'R', b'R', b'R', b'R', b'I', b'I', b'I', b'M', b'T', b'T', b'T', b'T', b'N', b'N',
            b'K', b'K', b'S', b'S', b'R', b'R', b'V', b'V', b'V', b'V', b'A', b'A', b'A', b'A',
            b'D', b'D', b'E', b'E', b'G', b'G', b'G', b'G',
        ],
        stops: 0x0000000000004000,
    },
    CodonTable {
        id: 30,
        forward: [
            b'F', b'F', b'L', b'L', b'S', b'S', b'S', b'S', b'Y', b'Y', b'E', b'E', b'C', b'C',
            b'*', b'W', b'L', b'L', b'L', b'L', b'P', b'P', b'P', b'P', b'H', b'H', b'Q', b'Q',
            b'R', b'R', b'R', b'R', b'I', b'I', b'I', b'M', b'T', b'T', b'T', b'T', b'N', b'N',
            b'K', b'K', b'S', b'S', b'R', b'R', b'V', b'V', b'V', b'V', b'A', b'A', b'A', b'A',
            b'D', b'D', b'E', b'E', b'G', b'G', b'G', b'G',
        ],
        stops: 0x0000000000004000,
    },
    CodonTable {
        id: 31,
        forward: [
            b'F', b'F', b'L', b'L', b'S', b'S', b'S', b'S', b'Y', b'Y', b'E', b'E', b'C', b'C',
            b'W', b'W', b'L', b'L', b'L', b'L', b'P', b'P', b'P', b'P', b'H', b'H', b'Q', b'Q',
            b'R', b'R', b'R', b'R', b'I', b'I', b'I', b'M', b'T', b'T', b'T', b'T', b'N', b'N',
            b'K', b'K', b'S', b'S', b'R', b'R', b'V', b'V', b'V', b'V', b'A', b'A', b'A', b'A',
            b'D', b'D', b'E', b'E', b'G', b'G', b'G', b'G',
        ],
        stops: 0x0000000000000c00,
    },
    CodonTable {
        id: 32,
        forward: [
            b'F', b'F', b'L', b'L', b'S', b'S', b'S', b'S', b'Y', b'Y', b'*', b'W', b'C', b'C',
            b'*', b'W', b'L', b'L', b'L', b'L', b'P', b'P', b'P', b'P', b'H', b'H', b'Q', b'Q',
            b'R', b'R', b'R', b'R', b'I', b'I', b'I', b'M', b'T', b'T', b'T', b'T', b'N', b'N',
            b'K', b'K', b'S', b'S', b'R', b'R', b'V', b'V', b'V', b'V', b'A', b'A', b'A', b'A',
            b'D', b'D', b'E', b'E', b'G', b'G', b'G', b'G',
        ],
        stops: 0x0000000000004400,
    },
    CodonTable {
        id: 33,
        forward: [
            b'F', b'F', b'L', b'L', b'S', b'S', b'S', b'S', b'Y', b'Y', b'Y', b'*', b'C', b'C',
            b'W', b'W', b'L', b'L', b'L', b'L', b'P', b'P', b'P', b'P', b'H', b'H', b'Q', b'Q',
            b'R', b'R', b'R', b'R', b'I', b'I', b'I', b'M', b'T', b'T', b'T', b'T', b'N', b'N',
            b'K', b'K', b'S', b'S', b'S', b'K', b'V', b'V', b'V', b'V', b'A', b'A', b'A', b'A',
            b'D', b'D', b'E', b'E', b'G', b'G', b'G', b'G',
        ],
        stops: 0x0000000000000800,
    },
];

pub fn table_by_id(id: u8) -> Option<&'static CodonTable> {
    CODON_TABLES.iter().find(|t| t.id == id)
}
