// Rust implementations of minimap: minimap2's C library through the
// minimap2 crate.

#[allow(non_snake_case)]
#[derive(Clone, Debug, Default)]
pub struct MinimapIndexHandle {
    pub path: String,
    pub preset: String,
    pub refNames: Vec<String>,
    pub refLens: Vec<i64>,
}

#[allow(non_snake_case)]
#[derive(Clone, Debug, Default)]
pub struct MinimapHit {
    pub target: i64,
    pub qStart: i64,
    pub qEnd: i64,
    pub tStart: i64,
    pub tEnd: i64,
    pub reverse: bool,
    pub matches: i64,
    pub blockLen: i64,
    pub mapq: i64,
    pub primary: bool,
    pub supplementary: bool,
    pub transStrand: i64,
    pub nm: i64,
    pub cigar: String,
}

type MinimapAligner = minimap2::Aligner<minimap2::Built>;

fn minimap_preset(name: &str) -> minimap2::Preset {
    use minimap2::Preset::*;
    match name {
        "sr" => Sr,
        "splice" => Splice,
        "splice:sr" => SpliceSr,
        "splice:hq" => SpliceHq,
        "map-ont" => MapOnt,
        "map-hifi" => MapHifi,
        "map-pb" => MapPb,
        "lr:hq" => LrHq,
        "asm5" => Asm5,
        "asm10" => Asm10,
        "asm20" => Asm20,
        "cdna" => Cdna,
        _ => panic!("minimap: unknown preset '{}'", name),
    }
}

fn minimap_threads(n: i64) -> usize {
    if n > 0 {
        n as usize
    } else {
        std::thread::available_parallelism().map(|k| k.get()).unwrap_or(1)
    }
}

fn minimap_builder(preset: &str, threads: i64) -> minimap2::Aligner<minimap2::PresetSet> {
    minimap2::Aligner::builder().preset(minimap_preset(preset)).with_index_threads(minimap_threads(threads)).with_cigar()
}

// Loaded aligners, by (path, preset). An index is loaded once and lives for
// the process.
fn minimap_registry() -> &'static std::sync::Mutex<std::collections::HashMap<(String, String), &'static MinimapAligner>> {
    static REG: std::sync::OnceLock<std::sync::Mutex<std::collections::HashMap<(String, String), &'static MinimapAligner>>> =
        std::sync::OnceLock::new();
    REG.get_or_init(|| std::sync::Mutex::new(std::collections::HashMap::new()))
}

fn minimap_get(path: &str, preset: &str, threads: i64) -> &'static MinimapAligner {
    let mut reg = minimap_registry().lock().unwrap_or_else(|p| p.into_inner());
    let key = (path.to_string(), preset.to_string());
    if let Some(a) = reg.get(&key) {
        return a;
    }
    if !std::path::Path::new(path).is_file() {
        panic!("minimap: no index or FASTA file {}", path);
    }
    let a = minimap_builder(preset, threads).with_index(path, None).unwrap_or_else(|e| panic!("minimap: cannot load {}: {}", path, e));
    let leaked: &'static MinimapAligner = Box::leak(Box::new(a));
    reg.insert(key, leaked);
    leaked
}

#[allow(non_snake_case)]
pub fn minimap_build_index(o: &MinimapOptsRs, fasta: &String, out: &String) -> String {
    if !std::path::Path::new(fasta).is_file() {
        panic!("buildMinimapIndex: no FASTA file {}", fasta);
    }
    minimap_builder(&o.preset, o.threads)
        .with_index(fasta, Some(out.as_str()))
        .unwrap_or_else(|e| panic!("buildMinimapIndex: cannot index {}: {}", fasta, e));
    std::path::absolute(out)
        .unwrap_or_else(|e| panic!("buildMinimapIndex: cannot make {} absolute: {}", out, e))
        .to_string_lossy()
        .into_owned()
}

#[derive(Clone, Debug, Default)]
pub struct MinimapOptsRs {
    pub preset: String,
    pub threads: i64,
}

pub fn minimap_load_index(o: &MinimapOptsRs, path: &String) -> MinimapIndexHandle {
    let a = minimap_get(path, &o.preset, o.threads);
    let n = a.n_seq() as usize;
    let mut names = Vec::with_capacity(n);
    let mut lens = Vec::with_capacity(n);
    for i in 0..n {
        let s = a.get_seq(i).unwrap_or_else(|| panic!("minimap: index {} has no sequence {}", path, i));
        let name = unsafe { std::ffi::CStr::from_ptr(s.name) }.to_string_lossy().into_owned();
        names.push(name);
        lens.push(s.len as i64);
    }
    MinimapIndexHandle { path: path.clone(), preset: o.preset.clone(), refNames: names, refLens: lens }
}

fn minimap_cigar(ops: &[(u32, u8)]) -> String {
    let mut s = String::new();
    for &(n, op) in ops {
        s.push_str(&n.to_string());
        s.push(b"MIDNSHP=X"[op as usize] as char);
    }
    s
}

fn minimap_hit(m: &minimap2::Mapping) -> MinimapHit {
    let (nm, cigar) = match &m.alignment {
        Some(a) => (a.nm as i64, a.cigar.as_ref().map(|c| minimap_cigar(c)).unwrap_or_default()),
        None => (0, String::new()),
    };
    MinimapHit {
        target: m.target_id as i64,
        qStart: m.query_start as i64,
        qEnd: m.query_end as i64,
        tStart: m.target_start as i64,
        tEnd: m.target_end as i64,
        reverse: m.strand == minimap2::Strand::Reverse,
        matches: m.match_len as i64,
        blockLen: m.block_len as i64,
        mapq: m.mapq as i64,
        primary: m.is_primary,
        supplementary: m.is_supplementary,
        transStrand: match m.trans_strand {
            Some(minimap2::Strand::Forward) => 1,
            Some(minimap2::Strand::Reverse) => -1,
            None => 0,
        },
        nm,
        cigar,
    }
}

fn minimap_of(h: &MinimapIndexHandle) -> &'static MinimapAligner {
    minimap_get(&h.path, &h.preset, 0)
}

pub fn minimap_align_reads(_anchor: i64, h: &MinimapIndexHandle, xs: &Vec<BioSeqRead>) -> Vec<Vec<MinimapHit>> {
    let a = minimap_of(h);
    xs.iter()
        .map(|r| {
            if r.bases.bases.is_empty() {
                return Vec::new();
            }
            let ms = a.map(&r.bases.bases, false, false, None, None, None).unwrap_or_else(|e| panic!("alignReads: '{}': {}", r.ann, e));
            ms.iter().map(minimap_hit).collect()
        })
        .collect()
}

pub fn minimap_align_pairs(_anchor: i64, h: &MinimapIndexHandle, xs: &Vec<(BioSeqRead, BioSeqRead)>) -> Vec<(Vec<MinimapHit>, Vec<MinimapHit>)> {
    let a = minimap_of(h);
    xs.iter()
        .map(|(r1, r2)| {
            if r1.bases.bases.is_empty() || r2.bases.bases.is_empty() {
                panic!("alignPairs: '{}': a mate is empty", r1.ann);
            }
            let (m1, m2) = a
                .map_pair(&r1.bases.bases, &r2.bases.bases, false, false, None, None, None)
                .unwrap_or_else(|e| panic!("alignPairs: '{}': {}", r1.ann, e));
            (m1.iter().map(minimap_hit).collect(), m2.iter().map(minimap_hit).collect())
        })
        .collect()
}

pub fn minimap_paf_text(_anchor: i64, h: &MinimapIndexHandle, xs: &Vec<BioSeqRead>, hits: &Vec<Vec<MinimapHit>>) -> String {
    if xs.len() != hits.len() {
        panic!("pafText: {} reads but {} alignment lists", xs.len(), hits.len());
    }
    let mut s = String::new();
    for (r, hs) in xs.iter().zip(hits) {
        minimap_paf_lines(&mut s, h, minimap_name(r), r.bases.bases.len(), hs);
    }
    s
}

pub fn minimap_paf_text_pairs(_anchor: i64, h: &MinimapIndexHandle, xs: &Vec<(BioSeqRead, BioSeqRead)>, hits: &Vec<(Vec<MinimapHit>, Vec<MinimapHit>)>) -> String {
    if xs.len() != hits.len() {
        panic!("pafTextPairs: {} pairs but {} alignment lists", xs.len(), hits.len());
    }
    let mut s = String::new();
    for ((r1, r2), (h1, h2)) in xs.iter().zip(hits) {
        minimap_paf_lines(&mut s, h, &format!("{}/1", minimap_name(r1)), r1.bases.bases.len(), h1);
        minimap_paf_lines(&mut s, h, &format!("{}/2", minimap_name(r2)), r2.bases.bases.len(), h2);
    }
    s
}

fn minimap_name(r: &BioSeqRead) -> &str {
    r.ann.split(|c: char| c == ' ' || c == '\t').next().unwrap_or("")
}

fn minimap_paf_lines(s: &mut String, h: &MinimapIndexHandle, name: &str, qlen: usize, hs: &[MinimapHit]) {
    use std::fmt::Write;
    for x in hs {
        let t = x.target as usize;
        let tp = if x.primary || x.supplementary { 'P' } else { 'S' };
        let _ = write!(
            s,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\tNM:i:{}\ttp:A:{}",
            name,
            qlen,
            x.qStart,
            x.qEnd,
            if x.reverse { '-' } else { '+' },
            h.refNames[t],
            h.refLens[t],
            x.tStart,
            x.tEnd,
            x.matches,
            x.blockLen,
            x.mapq,
            x.nm,
            tp
        );
        if x.transStrand != 0 {
            let _ = write!(s, "\tts:A:{}", if x.transStrand > 0 { '+' } else { '-' });
        }
        if !x.cigar.is_empty() {
            let _ = write!(s, "\tcg:Z:{}", x.cigar);
        }
        s.push('\n');
    }
}
