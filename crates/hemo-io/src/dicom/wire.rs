//! Bounded DICOM element traversal. Values borrow the upload; unknown/private
//! primitive tags are skipped without copies and never leave this module.
use crate::util::{Endian, malformed, slice};
use hemo_core::{Error, Result};
use std::collections::BTreeMap;

pub(super) type Tag = (u16, u16);
pub(super) type Elements<'a> = BTreeMap<Tag, Value<'a>>;
pub(super) enum Value<'a> {
    Bytes(&'a [u8]),
    Items(Vec<Elements<'a>>),
    PixelFragments(Encapsulated<'a>),
}
pub(super) struct Fragment<'a> {
    pub offset: usize,
    pub bytes: &'a [u8],
}
pub(super) struct Encapsulated<'a> {
    pub offset_table: &'a [u8],
    pub fragments: Vec<Fragment<'a>>,
}
#[derive(Clone, Copy)]
pub(super) struct Syntax {
    pub endian: Endian,
    pub explicit: bool,
}
pub(super) struct Parser<'a> {
    bytes: &'a [u8],
    pub offset: usize,
    count: usize,
}
impl<'a> Parser<'a> {
    pub fn new(bytes: &'a [u8], offset: usize) -> Self {
        Self {
            bytes,
            offset,
            count: 0,
        }
    }
    pub fn remaining(&self) -> &'a [u8] {
        &self.bytes[self.offset..]
    }
    pub fn metadata(&mut self) -> Result<Elements<'a>> {
        let mut elements = BTreeMap::new();
        while self.offset < self.bytes.len() && Endian::Little.u16(&self.bytes[self.offset..])? == 2
        {
            let (tag, value) = self.element(
                Syntax {
                    endian: Endian::Little,
                    explicit: true,
                },
                self.bytes.len(),
                0,
            )?;
            if elements.insert(tag, value).is_some() {
                return Err(malformed());
            }
        }
        Ok(elements)
    }
    pub fn dataset(&mut self, syntax: Syntax) -> Result<Elements<'a>> {
        self.elements(syntax, self.bytes.len(), 0, None)
    }
    fn elements(
        &mut self,
        syntax: Syntax,
        end: usize,
        depth: usize,
        terminator: Option<Tag>,
    ) -> Result<Elements<'a>> {
        if depth > 32 {
            return Err(Error::ResourceLimit("DICOM nesting depth"));
        }
        let mut values = BTreeMap::new();
        while self.offset < end {
            let tag = self.tag(syntax.endian, end)?;
            if Some(tag) == terminator {
                if syntax.endian.u32(slice(self.bytes, self.offset + 4, 4)?)? != 0 {
                    return Err(malformed());
                }
                self.offset += 8;
                return Ok(values);
            }
            if tag.0 == 0xfffe {
                return Err(malformed());
            }
            let (tag, value) = self.element(syntax, end, depth)?;
            if values.insert(tag, value).is_some() {
                return Err(Error::InvalidInput("duplicate DICOM tag"));
            }
        }
        if self.offset != end || terminator.is_some() {
            return Err(malformed());
        }
        Ok(values)
    }
    fn tag(&self, endian: Endian, end: usize) -> Result<Tag> {
        let b = slice(self.bytes, self.offset, 8)?;
        if self.offset + 8 > end {
            return Err(malformed());
        }
        Ok((endian.u16(b)?, endian.u16(&b[2..])?))
    }
    fn element(&mut self, syntax: Syntax, end: usize, depth: usize) -> Result<(Tag, Value<'a>)> {
        self.count += 1;
        if self.count > 1_000_000 {
            return Err(Error::ResourceLimit("DICOM element count"));
        }
        let tag = self.tag(syntax.endian, end)?;
        let (length, sequence) = if syntax.explicit {
            let vr = slice(self.bytes, self.offset + 4, 2)?;
            let long = matches!(
                vr,
                b"OB"
                    | b"OD"
                    | b"OF"
                    | b"OL"
                    | b"OV"
                    | b"OW"
                    | b"SQ"
                    | b"SV"
                    | b"UC"
                    | b"UN"
                    | b"UR"
                    | b"UT"
                    | b"UV"
            );
            if !long
                && !matches!(
                    vr,
                    b"AE"
                        | b"AS"
                        | b"AT"
                        | b"CS"
                        | b"DA"
                        | b"DS"
                        | b"DT"
                        | b"FD"
                        | b"FL"
                        | b"IS"
                        | b"LO"
                        | b"LT"
                        | b"PN"
                        | b"SH"
                        | b"SL"
                        | b"SS"
                        | b"ST"
                        | b"TM"
                        | b"UI"
                        | b"UL"
                        | b"US"
                )
            {
                return Err(malformed());
            }
            if long {
                if self.offset + 12 > end || slice(self.bytes, self.offset + 6, 2)? != [0, 0] {
                    return Err(malformed());
                }
                let length = syntax.endian.u32(slice(self.bytes, self.offset + 8, 4)?)?;
                self.offset += 12;
                (length, vr == b"SQ")
            } else {
                let length = syntax.endian.u16(slice(self.bytes, self.offset + 6, 2)?)? as u32;
                self.offset += 8;
                (length, false)
            }
        } else {
            let length = syntax.endian.u32(slice(self.bytes, self.offset + 4, 4)?)?;
            self.offset += 8;
            (
                length,
                matches!(
                    tag,
                    (0x5200, 0x9229)
                        | (0x5200, 0x9230)
                        | (0x0028, 0x9110)
                        | (0x0020, 0x9116)
                        | (0x0020, 0x9113)
                        | (0x0020, 0x9111)
                        | (0x0028, 0x9145)
                        | (0x0028, 0x3000)
                ),
            )
        };
        if tag == (0x7fe0, 0x0010) && length == u32::MAX {
            return Ok((tag, Value::PixelFragments(self.fragments(syntax, end)?)));
        }
        if sequence || length == u32::MAX {
            let sequence_end = if length == u32::MAX {
                end
            } else {
                self.offset
                    .checked_add(length as usize)
                    .filter(|&v| v <= end)
                    .ok_or_else(malformed)?
            };
            let items = self.items(syntax, sequence_end, depth + 1, length == u32::MAX)?;
            return Ok((tag, Value::Items(items)));
        }
        if length % 2 != 0 {
            return Err(malformed());
        }
        let finish = self
            .offset
            .checked_add(length as usize)
            .filter(|&v| v <= end)
            .ok_or_else(malformed)?;
        let value = slice(self.bytes, self.offset, length as usize)?;
        self.offset = finish;
        Ok((tag, Value::Bytes(value)))
    }
    fn items(
        &mut self,
        syntax: Syntax,
        end: usize,
        depth: usize,
        undefined: bool,
    ) -> Result<Vec<Elements<'a>>> {
        let mut items = Vec::new();
        while self.offset < end {
            let tag = self.tag(syntax.endian, end)?;
            let length = syntax.endian.u32(slice(self.bytes, self.offset + 4, 4)?)?;
            self.offset += 8;
            if tag == (0xfffe, 0xe0dd) && undefined && length == 0 {
                return Ok(items);
            }
            if tag != (0xfffe, 0xe000) {
                return Err(malformed());
            }
            self.count += 1;
            if self.count > 1_000_000 {
                return Err(Error::ResourceLimit("DICOM item count"));
            }
            let item_end = if length == u32::MAX {
                end
            } else {
                self.offset
                    .checked_add(length as usize)
                    .filter(|&v| v <= end)
                    .ok_or_else(malformed)?
            };
            items.push(self.elements(
                syntax,
                item_end,
                depth,
                if length == u32::MAX {
                    Some((0xfffe, 0xe00d))
                } else {
                    None
                },
            )?);
        }
        if undefined || self.offset != end {
            return Err(malformed());
        }
        Ok(items)
    }
    fn fragments(&mut self, syntax: Syntax, end: usize) -> Result<Encapsulated<'a>> {
        let mut offset_table = None;
        let mut fragments = Vec::new();
        let mut first = 0;
        while self.offset < end {
            let start = self.offset;
            let tag = self.tag(syntax.endian, end)?;
            let length = syntax.endian.u32(slice(self.bytes, self.offset + 4, 4)?)? as usize;
            self.offset += 8;
            if tag == (0xfffe, 0xe0dd) && length == 0 {
                return Ok(Encapsulated {
                    offset_table: offset_table.ok_or_else(malformed)?,
                    fragments,
                });
            }
            if tag != (0xfffe, 0xe000) || !length.is_multiple_of(2) {
                return Err(malformed());
            }
            let finish = self
                .offset
                .checked_add(length)
                .filter(|&n| n <= end)
                .ok_or_else(malformed)?;
            let value = slice(self.bytes, self.offset, length)?;
            self.offset = finish;
            if offset_table.is_none() {
                if !length.is_multiple_of(4) {
                    return Err(malformed());
                }
                offset_table = Some(value);
                first = self.offset;
            } else {
                if fragments.len() >= 100_000 || value.is_empty() {
                    return Err(Error::ResourceLimit("DICOM fragment count or size"));
                }
                fragments.push(Fragment {
                    offset: start - first,
                    bytes: value,
                });
            }
        }
        Err(malformed())
    }
}

pub(super) fn bytes<'a>(elements: &Elements<'a>, tag: Tag) -> Result<&'a [u8]> {
    match elements.get(&tag) {
        Some(Value::Bytes(value)) => Ok(value),
        _ => Err(Error::InvalidInput(
            "required DICOM attribute is missing or has wrong representation",
        )),
    }
}
pub(super) fn items<'a, 'b>(elements: &'b Elements<'a>, tag: Tag) -> Result<&'b [Elements<'a>]> {
    match elements.get(&tag) {
        Some(Value::Items(value)) => Ok(value),
        _ => Err(malformed()),
    }
}
pub(super) fn text<'a>(elements: &Elements<'a>, tag: Tag) -> Result<&'a str> {
    std::str::from_utf8(bytes(elements, tag)?)
        .map(|s| s.trim_matches(['\0', ' ']))
        .map_err(|_| malformed())
}
