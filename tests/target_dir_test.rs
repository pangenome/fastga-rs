//! FastGA runs in the query's directory: a target in another directory must still be found.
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
