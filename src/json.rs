//! JSON, read and written exactly as Python's json module does.

#[derive(Clone, PartialEq)]
pub enum Json {
    Null,
    Bool(bool),
    Int(i64),
    Float(f64),
    Text(String),
    List(Vec<Json>),
    /// Keys stay in the order in which they were added.
    Map(Vec<(String, Json)>),
}

/// A float as Python prints it: the shortest digits that give it back, with an exponent below 1e-4 or from 1e16.
pub fn python_float(value: f64) -> String {
    if value.is_nan() {
        return "NaN".to_string();
    }
    if value.is_infinite() {
        return if value > 0.0 { "Infinity" } else { "-Infinity" }.to_string();
    }
    let size = value.abs();
    if size != 0.0 && (size < 1e-4 || size >= 1e16) {
        let text = format!("{value:e}");
        let (digits, exponent) = text.split_once('e').unwrap();
        let (sign, exponent) = match exponent.strip_prefix('-') {
            Some(rest) => ('-', rest),
            None => ('+', exponent),
        };
        let zero = if exponent.len() < 2 { "0" } else { "" };
        return format!("{digits}e{sign}{zero}{exponent}");
    }
    let text = format!("{value}");
    if text.contains('.') { text } else { text + ".0" }
}

pub fn quoted(text: &str) -> String {
    let mut out = String::from("\"");
    for c in text.chars() {
        match c {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            '\u{8}' => out.push_str("\\b"),
            '\u{c}' => out.push_str("\\f"),
            ' '..='~' => out.push(c),
            _ => {
                let mut units = [0u16; 2];
                for unit in c.encode_utf16(&mut units).iter() {
                    out.push_str(&format!("\\u{unit:04x}"));
                }
            }
        }
    }
    out.push('"');
    out
}

impl Json {
    pub fn text(text: &str) -> Json {
        Json::Text(text.to_string())
    }

    pub fn get(&self, key: &str) -> Option<&Json> {
        if let Json::Map(items) = self {
            for (name, value) in items {
                if name == key {
                    return Some(value);
                }
            }
        }
        None
    }

    pub fn as_int(&self) -> Option<i64> {
        if let Json::Int(value) = self { Some(*value) } else { None }
    }

    pub fn as_float(&self) -> Option<f64> {
        match self {
            Json::Int(value) => Some(*value as f64),
            Json::Float(value) => Some(*value),
            _ => None,
        }
    }

    pub fn as_text(&self) -> Option<&str> {
        if let Json::Text(text) = self { Some(text.as_str()) } else { None }
    }

    pub fn items(&self) -> &[(String, Json)] {
        if let Json::Map(items) = self { items.as_slice() } else { &[] }
    }

    /// Writes the value. With `indent`, every item gets its own line, 4 spaces deeper than what holds it.
    pub fn write(&self, out: &mut String, indent: Option<usize>) {
        match self {
            Json::Null => out.push_str("null"),
            Json::Bool(value) => out.push_str(if *value { "true" } else { "false" }),
            Json::Int(value) => out.push_str(&value.to_string()),
            Json::Float(value) => out.push_str(&python_float(*value)),
            Json::Text(text) => out.push_str(&quoted(text)),
            Json::List(items) => {
                out.push('[');
                for i in 0..items.len() {
                    separate(out, i, indent);
                    items[i].write(out, indent.map(|n| n + 4));
                }
                close(out, items.len(), indent, ']');
            }
            Json::Map(items) => {
                out.push('{');
                for i in 0..items.len() {
                    separate(out, i, indent);
                    out.push_str(&quoted(&items[i].0));
                    out.push_str(": ");
                    items[i].1.write(out, indent.map(|n| n + 4));
                }
                close(out, items.len(), indent, '}');
            }
        }
    }

    pub fn compact(&self) -> String {
        let mut out = String::new();
        self.write(&mut out, None);
        out
    }

    pub fn parse(text: &[u8]) -> Option<Json> {
        let mut reader = Reader { text, at: 0 };
        let value = reader.value(0)?;
        reader.space();
        if reader.at == text.len() { Some(value) } else { None }
    }
}

fn separate(out: &mut String, index: usize, indent: Option<usize>) {
    match indent {
        Some(depth) => {
            out.push_str(if index > 0 { ",\n" } else { "\n" });
            spaces(out, depth + 4);
        }
        None => {
            if index > 0 {
                out.push_str(", ");
            }
        }
    }
}

fn close(out: &mut String, count: usize, indent: Option<usize>, bracket: char) {
    if let Some(depth) = indent {
        if count > 0 {
            out.push('\n');
            spaces(out, depth);
        }
    }
    out.push(bracket);
}

fn spaces(out: &mut String, count: usize) {
    for _ in 0..count {
        out.push(' ');
    }
}

const MAX_DEPTH: usize = 100;

struct Reader<'a> {
    text: &'a [u8],
    at: usize,
}

impl<'a> Reader<'a> {
    fn space(&mut self) {
        while self.at < self.text.len() && matches!(self.text[self.at], b' ' | b'\n' | b'\r' | b'\t') {
            self.at += 1;
        }
    }

    fn take(&mut self, word: &str) -> bool {
        if self.text[self.at..].starts_with(word.as_bytes()) {
            self.at += word.len();
            return true;
        }
        false
    }

    fn value(&mut self, depth: usize) -> Option<Json> {
        self.space();
        if self.at >= self.text.len() || depth > MAX_DEPTH {
            return None;
        }
        match self.text[self.at] {
            b'{' => {
                self.at += 1;
                let mut items = Vec::new();
                self.space();
                if self.take("}") {
                    return Some(Json::Map(items));
                }
                loop {
                    self.space();
                    let key = self.string()?;
                    self.space();
                    if !self.take(":") {
                        return None;
                    }
                    items.push((key, self.value(depth + 1)?));
                    self.space();
                    if self.take("}") {
                        return Some(Json::Map(items));
                    }
                    if !self.take(",") {
                        return None;
                    }
                }
            }
            b'[' => {
                self.at += 1;
                let mut items = Vec::new();
                self.space();
                if self.take("]") {
                    return Some(Json::List(items));
                }
                loop {
                    items.push(self.value(depth + 1)?);
                    self.space();
                    if self.take("]") {
                        return Some(Json::List(items));
                    }
                    if !self.take(",") {
                        return None;
                    }
                }
            }
            b'"' => Some(Json::Text(self.string()?)),
            b't' => if self.take("true") { Some(Json::Bool(true)) } else { None },
            b'f' => if self.take("false") { Some(Json::Bool(false)) } else { None },
            b'n' => if self.take("null") { Some(Json::Null) } else { None },
            _ => self.number(),
        }
    }

    fn number(&mut self) -> Option<Json> {
        let start = self.at;
        while self.at < self.text.len()
            && matches!(self.text[self.at], b'0'..=b'9' | b'-' | b'+' | b'.' | b'e' | b'E')
        {
            self.at += 1;
        }
        let text = std::str::from_utf8(&self.text[start..self.at]).ok()?;
        if let Ok(value) = text.parse::<i64>() {
            return Some(Json::Int(value));
        }
        match text.parse::<f64>() {
            Ok(value) => Some(Json::Float(value)),
            Err(_) => None,
        }
    }

    fn unit(&mut self) -> Option<u32> {
        let mut value = 0;
        for _ in 0..4 {
            if self.at >= self.text.len() {
                return None;
            }
            value = value * 16 + (self.text[self.at] as char).to_digit(16)?;
            self.at += 1;
        }
        Some(value)
    }

    fn string(&mut self) -> Option<String> {
        if !self.take("\"") {
            return None;
        }
        let mut bytes = Vec::new();
        while self.at < self.text.len() {
            let c = self.text[self.at];
            self.at += 1;
            if c == b'"' {
                return String::from_utf8(bytes).ok();
            }
            if c != b'\\' {
                bytes.push(c);
                continue;
            }
            if self.at >= self.text.len() {
                return None;
            }
            let escape = self.text[self.at];
            self.at += 1;
            let c = match escape {
                b'n' => '\n',
                b't' => '\t',
                b'r' => '\r',
                b'b' => '\u{8}',
                b'f' => '\u{c}',
                b'"' | b'\\' | b'/' => escape as char,
                b'u' => {
                    let mut code = self.unit()?;
                    if code >= 0xd800 && code < 0xdc00 && self.take("\\u") {
                        let low = self.unit()?;
                        code = 0x10000 + ((code - 0xd800) << 10) + (low.wrapping_sub(0xdc00) & 0x3ff);
                    }
                    char::from_u32(code)?
                }
                _ => return None,
            };
            let mut space = [0u8; 4];
            bytes.extend_from_slice(c.encode_utf8(&mut space).as_bytes());
        }
        None
    }
}
