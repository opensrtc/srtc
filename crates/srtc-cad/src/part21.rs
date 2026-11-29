//! Streaming ISO 10303-21 (STEP Part 21) scanner and record parser.
//!
//! This is the pure-Rust half of the assembly pipeline
//! (docs/STEP_IMPORT_PLAN.md §3, Stage 1): one pass over the file builds an
//! entity index — byte ranges, outgoing `#id` references, and a by-type map
//! for the handful of entity types the assembly walker cares about — without
//! ever materializing the whole file. Argument parsing happens later, on
//! demand, by re-reading single records via their byte offsets.

use std::collections::HashMap;
use std::fs::File;
use std::io::{BufReader, Read, Seek, SeekFrom};
use std::path::Path;

use anyhow::{anyhow, bail, Context, Result};

/// Entity types indexed in [`Part21Index::by_type`]. Everything else is still
/// scanned (offsets + refs) but not type-tagged, keeping memory O(entities)
/// with a small constant.
const WATCHED_TYPES: &[&str] = &[
    "PRODUCT",
    "PRODUCT_DEFINITION",
    "PRODUCT_DEFINITION_SHAPE",
    "NEXT_ASSEMBLY_USAGE_OCCURRENCE",
    "SHAPE_DEFINITION_REPRESENTATION",
    "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION",
    "REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION",
    "SHAPE_REPRESENTATION_RELATIONSHIP",
    "ITEM_DEFINED_TRANSFORMATION",
    "AXIS2_PLACEMENT_3D",
    "SI_UNIT",
    "LENGTH_UNIT",
    "CONVERSION_BASED_UNIT",
];

#[derive(Debug, Clone, Copy)]
pub struct EntitySpan {
    /// Byte offset of the `#` that starts the record.
    pub start: u64,
    /// Byte length of the record including the terminating `;`.
    pub len: u32,
    /// Range into [`Part21Index::ref_arena`].
    refs_start: u32,
    refs_len: u32,
}

#[derive(Debug, Default)]
pub struct Part21Index {
    pub entities: HashMap<u32, EntitySpan>,
    /// Watched type name → entity ids (complex records register every leg).
    pub by_type: HashMap<&'static str, Vec<u32>>,
    ref_arena: Vec<u32>,
    /// Raw HEADER section text (`HEADER;` .. `ENDSEC;`), for FILE_SCHEMA reuse.
    pub header: String,
}

impl Part21Index {
    pub fn refs(&self, id: u32) -> &[u32] {
        match self.entities.get(&id) {
            Some(e) => {
                let s = e.refs_start as usize;
                &self.ref_arena[s..s + e.refs_len as usize]
            }
            None => &[],
        }
    }

    pub fn ids_of(&self, type_name: &str) -> &[u32] {
        self.by_type
            .get(type_name)
            .map(Vec::as_slice)
            .unwrap_or(&[])
    }

    /// `FILE_SCHEMA` line from the header, if present.
    pub fn file_schema(&self) -> Option<&str> {
        let start = self.header.find("FILE_SCHEMA")?;
        let end = self.header[start..].find(';')?;
        Some(&self.header[start..start + end + 1])
    }
}

fn watched(name: &str) -> Option<&'static str> {
    WATCHED_TYPES.iter().copied().find(|w| *w == name)
}

/// Scanner state machine over the byte stream.
struct Scanner {
    index: Part21Index,
    offset: u64,
    state: State,
    /// Accumulates pre-DATA text so the HEADER section can be captured.
    prelude: Vec<u8>,
    in_data: bool,
    // Current record accumulation.
    rec_id: u32,
    rec_start: u64,
    rec_refs: Vec<u32>,
    token: Vec<u8>,
    seen_eq: bool,
    pending_num: u64,
}

#[derive(Clone, Copy, PartialEq)]
enum State {
    Idle,
    Comment { prev_star: bool, in_record: bool },
    RecordId,
    RecordBody,
    BodyString,
    BodyRef,
}

impl Scanner {
    fn new() -> Self {
        Scanner {
            index: Part21Index::default(),
            offset: 0,
            state: State::Idle,
            prelude: Vec::new(),
            in_data: false,
            rec_id: 0,
            rec_start: 0,
            rec_refs: Vec::new(),
            token: Vec::new(),
            seen_eq: false,
            pending_num: 0,
        }
    }

    fn flush_type_token(&mut self) {
        if self.token.is_empty() {
            return;
        }
        if let Ok(name) = std::str::from_utf8(&self.token) {
            if let Some(w) = watched(name) {
                self.index.by_type.entry(w).or_default().push(self.rec_id);
            }
        }
        self.token.clear();
    }

    fn finish_record(&mut self, end_offset: u64) {
        let refs_start = self.index.ref_arena.len() as u32;
        self.index.ref_arena.extend_from_slice(&self.rec_refs);
        self.index.entities.insert(
            self.rec_id,
            EntitySpan {
                start: self.rec_start,
                len: (end_offset + 1 - self.rec_start) as u32,
                refs_start,
                refs_len: self.rec_refs.len() as u32,
            },
        );
        self.rec_refs.clear();
        self.state = State::Idle;
    }

    fn push(&mut self, byte: u8) {
        let b = byte;
        match self.state {
            State::Idle => {
                if !self.in_data {
                    self.prelude.push(b);
                    if self.prelude.ends_with(b"DATA;") {
                        self.in_data = true;
                    }
                }
                match b {
                    b'#' if self.in_data => {
                        self.rec_id = 0;
                        self.rec_start = self.offset;
                        self.state = State::RecordId;
                    }
                    b'/' => {
                        // Potential comment; resolved on the next byte. A bare
                        // '/' outside a record is not valid Part-21 anyway.
                        self.state = State::Comment {
                            prev_star: false,
                            in_record: false,
                        };
                    }
                    _ => {}
                }
            }
            State::Comment { in_record, .. } => {
                // We enter with the byte after '/'; require '*' then run to "*/".
                if let State::Comment { prev_star, .. } = self.state {
                    if b == b'/' && prev_star {
                        self.state = if in_record {
                            State::RecordBody
                        } else {
                            State::Idle
                        };
                    } else {
                        self.state = State::Comment {
                            prev_star: b == b'*',
                            in_record,
                        };
                    }
                }
            }
            State::RecordId => match b {
                b'0'..=b'9' => {
                    self.rec_id = self.rec_id * 10 + (b - b'0') as u32;
                }
                b'=' => {
                    self.seen_eq = true;
                    self.token.clear();
                    self.state = State::RecordBody;
                }
                b' ' | b'\t' | b'\r' | b'\n' => {}
                _ => {
                    // Not an entity record (e.g. `#` inside header); bail out.
                    self.state = State::Idle;
                }
            },
            State::RecordBody => match b {
                b'\'' => {
                    self.flush_type_token();
                    self.state = State::BodyString;
                }
                b'#' => {
                    self.flush_type_token();
                    self.pending_num = 0;
                    self.state = State::BodyRef;
                }
                b';' => {
                    self.flush_type_token();
                    self.finish_record(self.offset);
                }
                b'/' => {
                    self.flush_type_token();
                    self.state = State::Comment {
                        prev_star: false,
                        in_record: true,
                    };
                }
                b'A'..=b'Z' | b'a'..=b'z' | b'0'..=b'9' | b'_' => {
                    // Type tokens only matter before the first '(' of each leg;
                    // cheap approximation: collect identifier runs and flush on
                    // '('. Runs elsewhere (enums, numbers) flush harmlessly.
                    self.token.push(b.to_ascii_uppercase());
                }
                b'(' => self.flush_type_token(),
                _ => self.token.clear(),
            },
            State::BodyString => {
                if b == b'\'' {
                    // '' escapes stay in-string: peeking is awkward in a byte
                    // machine, but a doubled quote just re-enters BodyString on
                    // the next quote, which is equivalent.
                    self.state = State::RecordBody;
                }
            }
            State::BodyRef => match b {
                b'0'..=b'9' => {
                    self.pending_num = self.pending_num * 10 + (b - b'0') as u64;
                }
                _ => {
                    self.rec_refs.push(self.pending_num as u32);
                    self.state = State::RecordBody;
                    self.push(b);
                    return; // offset already advanced by the re-dispatch
                }
            },
        }
        self.offset += 1;
    }
}

/// One streaming pass; returns the entity index.
pub fn scan(path: &Path) -> Result<Part21Index> {
    let file = File::open(path).with_context(|| format!("opening {}", path.display()))?;
    let mut reader = BufReader::with_capacity(4 << 20, file);
    let mut scanner = Scanner::new();
    let mut buf = vec![0u8; 1 << 20];
    loop {
        let n = reader.read(&mut buf)?;
        if n == 0 {
            break;
        }
        for &b in &buf[..n] {
            scanner.push(b);
        }
    }
    if scanner.index.entities.is_empty() {
        bail!("{} contains no Part-21 entity records", path.display());
    }
    let prelude = String::from_utf8_lossy(&scanner.prelude);
    if let (Some(h), Some(e)) = (prelude.find("HEADER;"), prelude.find("ENDSEC;")) {
        if e > h {
            scanner.index.header = prelude[h..e + "ENDSEC;".len()].to_string();
        }
    }
    Ok(scanner.index)
}

/// Read one record's raw text back from the source file.
pub fn read_record(file: &mut File, span: EntitySpan) -> Result<String> {
    file.seek(SeekFrom::Start(span.start))?;
    let mut buf = vec![0u8; span.len as usize];
    file.read_exact(&mut buf)?;
    String::from_utf8(buf).map_err(|e| anyhow!("record is not UTF-8: {e}"))
}

// ── On-demand argument parsing ───────────────────────────────────────────────

#[derive(Debug, Clone, PartialEq)]
pub enum Value {
    Ref(u32),
    Num(f64),
    Str(String),
    /// `.MILLI.`, `.T.`, …
    Enum(String),
    List(Vec<Value>),
    /// `$`
    Null,
    /// `*`
    Star,
}

/// Parse a simple record `#id = TYPE(args);` → `(TYPE, args)`.
pub fn parse_simple(record: &str) -> Result<(String, Vec<Value>)> {
    let body = record_body(record)?;
    let p = &mut Cursor::new(body);
    p.skip_ws();
    let name = p.ident()?;
    p.skip_ws();
    p.expect('(')?;
    let args = p.arg_list()?;
    Ok((name, args))
}

/// Parse a complex record `#id = (TYPE1(args) TYPE2(args) …);`.
pub fn parse_complex(record: &str) -> Result<Vec<(String, Vec<Value>)>> {
    let body = record_body(record)?;
    let p = &mut Cursor::new(body);
    p.skip_ws();
    p.expect('(')?;
    let mut legs = Vec::new();
    loop {
        p.skip_ws();
        if p.peek() == Some(')') {
            p.next();
            break;
        }
        let name = p.ident()?;
        p.skip_ws();
        p.expect('(')?;
        legs.push((name, p.arg_list()?));
    }
    Ok(legs)
}

/// Either form, normalized to a list of (type, args) legs.
pub fn parse_record(record: &str) -> Result<Vec<(String, Vec<Value>)>> {
    let body = record_body(record)?;
    if body.trim_start().starts_with('(') {
        parse_complex(record)
    } else {
        parse_simple(record).map(|leg| vec![leg])
    }
}

fn record_body(record: &str) -> Result<&str> {
    let eq = record
        .find('=')
        .ok_or_else(|| anyhow!("record has no '=': {record:.60}"))?;
    Ok(record[eq + 1..].trim_end_matches(|c: char| c == ';' || c.is_whitespace()))
}

struct Cursor<'a> {
    s: &'a [u8],
    i: usize,
}

impl<'a> Cursor<'a> {
    fn new(s: &'a str) -> Self {
        Cursor {
            s: s.as_bytes(),
            i: 0,
        }
    }
    fn peek(&self) -> Option<char> {
        self.s.get(self.i).map(|&b| b as char)
    }
    fn next(&mut self) -> Option<char> {
        let c = self.peek();
        if c.is_some() {
            self.i += 1;
        }
        c
    }
    fn skip_ws(&mut self) {
        while matches!(self.peek(), Some(c) if c.is_ascii_whitespace()) {
            self.i += 1;
        }
    }
    fn expect(&mut self, c: char) -> Result<()> {
        if self.next() == Some(c) {
            Ok(())
        } else {
            bail!("expected '{c}' at byte {} of record body", self.i)
        }
    }
    fn ident(&mut self) -> Result<String> {
        let start = self.i;
        while matches!(self.peek(), Some(c) if c.is_ascii_alphanumeric() || c == '_') {
            self.i += 1;
        }
        if self.i == start {
            bail!("expected identifier at byte {start}");
        }
        Ok(std::str::from_utf8(&self.s[start..self.i])?.to_uppercase())
    }

    /// Parse `arg, arg, …)` (the opening '(' already consumed).
    fn arg_list(&mut self) -> Result<Vec<Value>> {
        let mut out = Vec::new();
        loop {
            self.skip_ws();
            match self.peek() {
                Some(')') => {
                    self.next();
                    return Ok(out);
                }
                Some(',') => {
                    self.next();
                }
                None => bail!("unterminated argument list"),
                _ => out.push(self.value()?),
            }
        }
    }

    fn value(&mut self) -> Result<Value> {
        self.skip_ws();
        match self.peek() {
            Some('#') => {
                self.next();
                let start = self.i;
                while matches!(self.peek(), Some(c) if c.is_ascii_digit()) {
                    self.i += 1;
                }
                let id: u32 = std::str::from_utf8(&self.s[start..self.i])?.parse()?;
                Ok(Value::Ref(id))
            }
            Some('$') => {
                self.next();
                Ok(Value::Null)
            }
            Some('*') => {
                self.next();
                Ok(Value::Star)
            }
            Some('\'') => {
                self.next();
                let mut out = String::new();
                loop {
                    match self.next() {
                        Some('\'') => {
                            if self.peek() == Some('\'') {
                                self.next();
                                out.push('\'');
                            } else {
                                break;
                            }
                        }
                        Some(c) => out.push(c),
                        None => bail!("unterminated string"),
                    }
                }
                Ok(Value::Str(out))
            }
            Some('.') => {
                self.next();
                let start = self.i;
                while matches!(self.peek(), Some(c) if c != '.') {
                    self.i += 1;
                }
                let name = std::str::from_utf8(&self.s[start..self.i])?.to_string();
                self.expect('.')?;
                Ok(Value::Enum(name))
            }
            Some('(') => {
                self.next();
                Ok(Value::List(self.arg_list()?))
            }
            Some(c) if c == '-' || c == '+' || c.is_ascii_digit() => {
                let start = self.i;
                while matches!(
                    self.peek(),
                    Some(c) if c.is_ascii_digit() || matches!(c, '-' | '+' | '.' | 'E' | 'e')
                ) {
                    self.i += 1;
                }
                let n: f64 = std::str::from_utf8(&self.s[start..self.i])?.parse()?;
                Ok(Value::Num(n))
            }
            Some(c) if c.is_ascii_alphabetic() => {
                // Typed value `NAME(args)` (rare in args, e.g. measure values).
                let name = self.ident()?;
                self.skip_ws();
                if self.peek() == Some('(') {
                    self.next();
                    Ok(Value::List(self.arg_list()?))
                } else {
                    Ok(Value::Enum(name))
                }
            }
            other => bail!("unexpected character {other:?} in argument"),
        }
    }
}

// Convenience accessors.
impl Value {
    pub fn as_ref_id(&self) -> Option<u32> {
        match self {
            Value::Ref(id) => Some(*id),
            _ => None,
        }
    }
    pub fn as_str(&self) -> Option<&str> {
        match self {
            Value::Str(s) => Some(s),
            _ => None,
        }
    }
    pub fn as_num(&self) -> Option<f64> {
        match self {
            Value::Num(n) => Some(*n),
            _ => None,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    const SAMPLE: &str = "\
ISO-10303-21;
HEADER;
FILE_DESCRIPTION((''),'2;1');
FILE_SCHEMA(('AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }'));
ENDSEC;
DATA;
#1 = PRODUCT('bolt;#99','has ''quotes'' and #fake refs',$,(#2));
#2 = PRODUCT_CONTEXT('',#3,'mechanical');
#3 = APPLICATION_CONTEXT('automotive design');
#4 = AXIS2_PLACEMENT_3D('',#5,#6,#7);
#5 = CARTESIAN_POINT('',(10.,-2.5,0.));
#6 = DIRECTION('',(0.,0.,1.));
#7 = DIRECTION('',(1.,0.,0.));
/* a comment with #1000 inside */
#8 = ( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) );
#10 = NEXT_ASSEMBLY_USAGE_OCCURRENCE('inst','','',#1,#2,$);
ENDSEC;
END-ISO-10303-21;
";

    fn sample_index() -> (tempfile::NamedTempFile, Part21Index) {
        let mut f = tempfile::NamedTempFile::new().unwrap();
        f.write_all(SAMPLE.as_bytes()).unwrap();
        let idx = scan(f.path()).unwrap();
        (f, idx)
    }

    #[test]
    fn scan_indexes_entities_and_refs() {
        let (_f, idx) = sample_index();
        assert_eq!(idx.entities.len(), 9);
        // String contents must not contribute refs; #1 references only #2.
        assert_eq!(idx.refs(1), &[2]);
        assert_eq!(idx.refs(4), &[5, 6, 7]);
        assert_eq!(idx.refs(10), &[1, 2]);
        // Comment refs ignored: nothing references #1000.
        assert!(idx.entities.values().all(|_| true));
        assert!(!idx.entities.contains_key(&1000));
    }

    #[test]
    fn scan_tags_watched_types_including_complex_legs() {
        let (_f, idx) = sample_index();
        assert_eq!(idx.ids_of("PRODUCT"), &[1]);
        assert_eq!(idx.ids_of("AXIS2_PLACEMENT_3D"), &[4]);
        assert_eq!(idx.ids_of("NEXT_ASSEMBLY_USAGE_OCCURRENCE"), &[10]);
        assert_eq!(idx.ids_of("SI_UNIT"), &[8]);
        assert_eq!(idx.ids_of("LENGTH_UNIT"), &[8]);
        assert!(idx.file_schema().unwrap().contains("AUTOMOTIVE_DESIGN"));
    }

    #[test]
    fn record_roundtrip_and_arg_parsing() {
        let (f, idx) = sample_index();
        let mut file = File::open(f.path()).unwrap();
        let rec = read_record(&mut file, idx.entities[&1]).unwrap();
        assert!(rec.starts_with("#1 = PRODUCT"));
        let (name, args) = parse_simple(&rec).unwrap();
        assert_eq!(name, "PRODUCT");
        assert_eq!(args[0].as_str(), Some("bolt;#99"));
        assert_eq!(args[1].as_str(), Some("has 'quotes' and #fake refs"));
        assert_eq!(args[2], Value::Null);
        assert_eq!(args[3], Value::List(vec![Value::Ref(2)]));
    }

    #[test]
    fn complex_record_parses_per_leg() {
        let (f, idx) = sample_index();
        let mut file = File::open(f.path()).unwrap();
        let rec = read_record(&mut file, idx.entities[&8]).unwrap();
        let legs = parse_complex(&rec).unwrap();
        let si = legs.iter().find(|(n, _)| n == "SI_UNIT").unwrap();
        assert_eq!(si.1[0], Value::Enum("MILLI".into()));
        assert_eq!(si.1[1], Value::Enum("METRE".into()));
    }

    #[test]
    fn cartesian_point_numbers() {
        let (f, idx) = sample_index();
        let mut file = File::open(f.path()).unwrap();
        let rec = read_record(&mut file, idx.entities[&5]).unwrap();
        let (_, args) = parse_simple(&rec).unwrap();
        let Value::List(coords) = &args[1] else {
            panic!("expected coord list");
        };
        assert_eq!(coords[0].as_num(), Some(10.0));
        assert_eq!(coords[1].as_num(), Some(-2.5));
    }
}
