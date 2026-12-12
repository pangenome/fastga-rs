//! FastGA runs in the query's directory: a target in another directory must
//! still be found, and the indices it builds stay out of the input directory.
use fastga_rs::orchestrator::FastGAOrchestrator;
use std::path::Path;

fn random_seq(len: usize, mut x: u64) -> String {
    (0..len)
        .map(|_| {
            x = x
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            b"ACGT"[(x >> 62) as usize] as char
        })
        .collect()
}

#[test]
fn target_in_another_directory() {
    let dir = tempfile::tempdir().unwrap();
    let seq = random_seq(20_000, 7);
    let write = |sub: &str, name: &str| {
        let d = dir.path().join(sub);
        std::fs::create_dir_all(&d).unwrap();
        let f = d.join(format!("{name}.fa"));
        std::fs::write(&f, format!(">{name}\n{seq}\n")).unwrap();
        f
    };
    let (query, target) = (write("q", "query"), write("t", "target"));
    let orchestrator = FastGAOrchestrator {
        temp_dir: dir.path().to_string_lossy().into_owned(),
        ..FastGAOrchestrator::new()
    };
    let index = |f: &Path| {
        let gdb = orchestrator.prepare_gdb(f).unwrap();
        orchestrator.create_index(&gdb, 10).unwrap();
    };
    index(&query);
    index(&target);
    let paf = orchestrator
        .align_with_existing_indices(&query, &target)
        .expect("FastGA must find the target in another directory");
    let paf = String::from_utf8(paf).unwrap();
    assert!(
        paf.lines()
            .any(|l| l.starts_with("query\t") && l.contains("\ttarget\t")),
        "no query vs target alignment:\n{paf}"
    );
    let aln = orchestrator.align_to_1aln(&query, &target).unwrap();
    assert!(Path::new(&aln).exists(), "no .1aln written");
}

/// FastGA builds the GDB/GIX of a FASTA in a per-run temp directory: nothing is
/// written next to the input, only the .1aln stays in the temp dir, and runs
/// on the same input at once do not clash.
#[test]
fn index_in_temp_dir_not_next_to_input() {
    let dir = tempfile::tempdir().unwrap();
    let (input, tmp) = (dir.path().join("in"), dir.path().join("tmp"));
    std::fs::create_dir_all(&input).unwrap();
    std::fs::create_dir_all(&tmp).unwrap();
    let fa = input.join("a.fa");
    let seq = random_seq(20_000, 11);
    std::fs::write(&fa, format!(">s1\n{seq}\n>s2\n{seq}\n")).unwrap();
    let orchestrator = FastGAOrchestrator {
        temp_dir: tmp.to_string_lossy().into_owned(),
        ..FastGAOrchestrator::new()
    };
    let pafs: Vec<Vec<u8>> = std::thread::scope(|s| {
        let runs: Vec<_> = (0..2)
            .map(|_| s.spawn(|| orchestrator.align_with_existing_indices(&fa, &fa).unwrap()))
            .collect();
        runs.into_iter().map(|h| h.join().unwrap()).collect()
    });
    assert!(!pafs[0].is_empty(), "no alignments");
    assert_eq!(pafs[0], pafs[1], "concurrent runs differ");
    let aln = orchestrator.align_to_1aln(&fa, &fa).unwrap();
    let ls = |d: &Path| {
        let mut v: Vec<String> = std::fs::read_dir(d)
            .unwrap()
            .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
            .collect();
        v.sort();
        v
    };
    assert_eq!(ls(&input), ["a.fa"]);
    let aln_name = Path::new(&aln).file_name().unwrap().to_string_lossy();
    assert_eq!(ls(&tmp), [aln_name.as_ref()]);
}

/// With haplotype_seeds and the same file as query and target, FastGA gets the
/// file once (self mode): no sequence is aligned to itself.
#[test]
fn haplotype_seeds_same_file_runs_self_mode() {
    let dir = tempfile::tempdir().unwrap();
    let fa = dir.path().join("a.fa");
    let (s1, s2) = (random_seq(20_000, 3), random_seq(20_000, 5));
    std::fs::write(&fa, format!(">s1\n{s1}\n>s2\n{s2}\n")).unwrap();
    let self_hits = |haplotype_seeds| {
        let orchestrator = FastGAOrchestrator {
            temp_dir: dir.path().to_string_lossy().into_owned(),
            haplotype_seeds,
            ..FastGAOrchestrator::new()
        };
        let paf = orchestrator.align_with_existing_indices(&fa, &fa).unwrap();
        let paf = String::from_utf8(paf).unwrap();
        paf.lines()
            .filter(|l| l.split('\t').next() == l.split('\t').nth(5))
            .count()
    };
    assert_eq!(self_hits(false), 2, "file given twice: self alignments");
    assert_eq!(self_hits(true), 0, "file given once: no self alignments");
}

/// A sequence shorter than a k-mer (fewer k-mers than GIXmake parts) aligns
/// without error: GIXmake used to write past its k-mer split vector and crash.
#[test]
fn sequence_shorter_than_a_kmer() {
    let dir = tempfile::tempdir().unwrap();
    let fa = dir.path().join("short.fa");
    std::fs::write(&fa, ">c\nCCATCACCCC\n").unwrap();
    let orchestrator = FastGAOrchestrator {
        temp_dir: dir.path().to_string_lossy().into_owned(),
        ..FastGAOrchestrator::new()
    };
    orchestrator.align_with_existing_indices(&fa, &fa).unwrap();
}

/// S288C chrV:443,001-444,000 (R64): in self mode it yields an empty local alignment.
const S288C_CHRV_443K: &str = concat!(
    "AGTACTGCTGCTACTAGTGTGCTGTCATACTActaatatattatcatatacaATATAAGAAGATGTCataaacattgaaa",
    "ataGTCATCAAATCtaatggaagctgaaattCAAGGgttgataatgtaataaaataaagaatgACAAAGTataaaaggaa",
    "gaagataGAGTAACATTATTATGTAGAGCTATCAATTCGCTTTTTGTAGATTCCTATTTTTTCTCGAGGAGAATTGCAGC",
    "ATATTCGTTCCACGTAATATTGCGGCCTTTAACAACAATGTaattccaacaattatctTAAAATTTGtctatatttttaa",
    "aaaagtaTGAACAATTACCAACATGTGGTACATATTGGAGGCCCGCAAAGCTGAGTTGGCATTCATTCATTCTTTAAGTT",
    "GAacaaaaagacaaaaagattttcaaaaaaaatatggtCTCTAGCGGGATCGAACCGCTGATCCCCGCGTTATTAGCACG",
    "GTGCCTTAACCAACTGGGCCAAGAGACCaaattttaatgaaatACTTTTACTGGAAAGAAGGTAACAAACCATGGAAGAT",
    "GCTTTTCTACCACCCATGAAAGTCTGAgatttttattaatgatgttggaataaaaatcaactatcatcttgagaaatggg",
    "tgaataattagataattgttgggattccattgttgataaaggctataatattaggtatacagaatatactagaagttctc",
    "ctcgaggatataggaatcctcaaaatggaatctatatttctacatactaatattacgattattcctcattccgttttata",
    "tgtttatattcattgatcctattacattatcaatccttgcgtttcagcttccactaatttagatgactatttctcatcat",
    "ttgcgtcatcttctaacaccgtatatgataatatactagtaatgtaaatactagttagtagatgatagttgatttctatt",
    "ccaacataccacccataatgtaatagatctaatgaatcca",
);

/// Self mode with min_length below 51 aligns without error: FastGA kept an empty local
/// alignment and failed to write its 0-byte trace ("Cannot write overlap gather file").
#[test]
fn min_length_below_51_in_self_mode() {
    let dir = tempfile::tempdir().unwrap();
    let fa = dir.path().join("a.fa");
    std::fs::write(&fa, format!(">A#0#c\n{S288C_CHRV_443K}\n")).unwrap();
    let orchestrator = FastGAOrchestrator {
        temp_dir: dir.path().to_string_lossy().into_owned(),
        haplotype_seeds: true,
        min_length: 1,
        num_threads: 1,
        ..FastGAOrchestrator::new()
    };
    orchestrator.align_with_existing_indices(&fa, &fa).unwrap();
}
