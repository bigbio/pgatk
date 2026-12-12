// Generated from Biopython 1.85 Bio.Data.CodonTable (NCBI genetic code table version 4.5).
// Index order: T=0, C=1, A=2, G=3; idx = b1*16 + b2*4 + b3.

#[derive(Clone, Copy, Debug)]
pub struct CodonTable {
    pub id: u8,
    /// One-letter amino acid per codon; b'*' for stop.
    pub forward: [u8; 64],
    /// Bitmask of stop codons (bit = codon index).
    pub stops: u64,
}

pub static CODON_TABLES: [CodonTable; 27] = [
    CodonTable {
        id: 1,
        forward: *b"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        stops: 0x0000000000004c00,
    },
    CodonTable {
        id: 2,
        forward: *b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSS**VVVVAAAADDEEGGGG",
        stops: 0x0000c00000000c00,
    },
    CodonTable {
        id: 3,
        forward: *b"FFLLSSSSYY**CCWWTTTTPPPPHHQQRRRRIIMMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        stops: 0x0000000000000c00,
    },
    CodonTable {
        id: 4,
        forward: *b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        stops: 0x0000000000000c00,
    },
    CodonTable {
        id: 5,
        forward: *b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSSSSVVVVAAAADDEEGGGG",
        stops: 0x0000000000000c00,
    },
    CodonTable {
        id: 6,
        forward: *b"FFLLSSSSYYQQCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        stops: 0x0000000000004000,
    },
    CodonTable {
        id: 9,
        forward: *b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNNKSSSSVVVVAAAADDEEGGGG",
        stops: 0x0000000000000c00,
    },
    CodonTable {
        id: 10,
        forward: *b"FFLLSSSSYY**CCCWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        stops: 0x0000000000000c00,
    },
    CodonTable {
        id: 11,
        forward: *b"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        stops: 0x0000000000004c00,
    },
    CodonTable {
        id: 12,
        forward: *b"FFLLSSSSYY**CC*WLLLSPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        stops: 0x0000000000004c00,
    },
    CodonTable {
        id: 13,
        forward: *b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSSGGVVVVAAAADDEEGGGG",
        stops: 0x0000000000000c00,
    },
    CodonTable {
        id: 14,
        forward: *b"FFLLSSSSYYY*CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNNKSSSSVVVVAAAADDEEGGGG",
        stops: 0x0000000000000800,
    },
    CodonTable {
        id: 15,
        forward: *b"FFLLSSSSYY*QCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        stops: 0x0000000000004400,
    },
    CodonTable {
        id: 16,
        forward: *b"FFLLSSSSYY*LCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        stops: 0x0000000000004400,
    },
    CodonTable {
        id: 21,
        forward: *b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNNKSSSSVVVVAAAADDEEGGGG",
        stops: 0x0000000000000c00,
    },
    CodonTable {
        id: 22,
        forward: *b"FFLLSS*SYY*LCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        stops: 0x0000000000004440,
    },
    CodonTable {
        id: 23,
        forward: *b"FF*LSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        stops: 0x0000000000004c04,
    },
    CodonTable {
        id: 24,
        forward: *b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSSKVVVVAAAADDEEGGGG",
        stops: 0x0000000000000c00,
    },
    CodonTable {
        id: 25,
        forward: *b"FFLLSSSSYY**CCGWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        stops: 0x0000000000000c00,
    },
    CodonTable {
        id: 26,
        forward: *b"FFLLSSSSYY**CC*WLLLAPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        stops: 0x0000000000004c00,
    },
    CodonTable {
        id: 27,
        forward: *b"FFLLSSSSYYQQCCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        stops: 0x0000000000004000,
    },
    CodonTable {
        id: 28,
        forward: *b"FFLLSSSSYYQQCCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        stops: 0x0000000000004c00,
    },
    CodonTable {
        id: 29,
        forward: *b"FFLLSSSSYYYYCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        stops: 0x0000000000004000,
    },
    CodonTable {
        id: 30,
        forward: *b"FFLLSSSSYYEECC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        stops: 0x0000000000004000,
    },
    CodonTable {
        id: 31,
        forward: *b"FFLLSSSSYYEECCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        stops: 0x0000000000000c00,
    },
    CodonTable {
        id: 32,
        forward: *b"FFLLSSSSYY*WCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        stops: 0x0000000000004400,
    },
    CodonTable {
        id: 33,
        forward: *b"FFLLSSSSYYY*CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSSKVVVVAAAADDEEGGGG",
        stops: 0x0000000000000800,
    },
];

pub fn table_by_id(id: u8) -> Option<&'static CodonTable> {
    CODON_TABLES.iter().find(|t| t.id == id)
}
