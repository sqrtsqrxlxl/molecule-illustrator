//! Character Map (View ▸ Character Map, WP-B): a page of 256 characters of
//! the current font. It inserts into the caption editor or the atom-label
//! editor and is inactive while neither is open. The last 8 characters used
//! stay in a row at the top.
use crate::editor::Editor;
use eframe::egui::*;

/// Pages of 256 code points (start, name).
pub const PAGES: [(u32, &str); 10] = [
    (0x0000, "Latin"),
    (0x0100, "Latin Extended"),
    (0x0300, "Greek"),
    (0x0400, "Cyrillic"),
    (0x2000, "Punctuation, scripts, currency"),
    (0x2100, "Letterlike, numbers, arrows"),
    (0x2200, "Mathematical operators"),
    (0x2300, "Technical"),
    (0x2500, "Box drawing and shapes"),
    (0x2600, "Symbols"),
];
pub const RECENT: usize = 8;

#[derive(Default)]
pub struct CharMap {
    pub open: bool,
    pub page: usize,
    pub recent: Vec<char>,
}
impl CharMap {
    /// Records a used character at the front of the recent row.
    pub fn used(&mut self, c: char) {
        self.recent.retain(|&x| x != c);
        self.recent.insert(0, c);
        self.recent.truncate(RECENT);
    }
}

/// Characters of `page` that `font` can draw (all printable ones when the
/// font is not installed).
pub fn characters(page: usize, font: Option<&str>) -> Vec<char> {
    let start = PAGES[page.min(PAGES.len() - 1)].0;
    let face = font.and_then(|f| crate::fonts::metrics(f, false, false));
    (start..start + 256)
        .filter_map(char::from_u32)
        .filter(|c| !c.is_control() && !c.is_whitespace())
        .filter(|&c| face.is_none_or(|f| f.glyph_index(c).is_some()))
        .collect()
}

/// The page selector, recent row and character grid. Returns the clicked
/// character.
pub fn grid(ui: &mut Ui, map: &mut CharMap, font: Option<&str>) -> Option<char> {
    let mut picked = None;
    ui.horizontal(|ui| {
        ui.label("Recent");
        for &c in map.recent.clone().iter() {
            if ui.button(c.to_string()).clicked() {
                picked = Some(c)
            }
        }
        if map.recent.is_empty() {
            ui.weak("none yet");
        }
    });
    ComboBox::from_id_salt("charmap-page")
        .selected_text(PAGES[map.page.min(PAGES.len() - 1)].1)
        .show_ui(ui, |ui| {
            for (k, (_, name)) in PAGES.iter().enumerate() {
                ui.selectable_value(&mut map.page, k, *name);
            }
        });
    ScrollArea::vertical()
        .id_salt("charmap-grid")
        .max_height(220.)
        .show(ui, |ui| {
            Grid::new("charmap-cells").spacing([2., 2.]).show(ui, |ui| {
                for (k, c) in characters(map.page, font).into_iter().enumerate() {
                    let r = ui
                        .add_sized([24., 24.], Button::new(RichText::new(c.to_string()).size(15.)))
                        .on_hover_ui(|ui| {
                            ui.label(RichText::new(c.to_string()).size(40.));
                            ui.small(format!("U+{:04X}", c as u32));
                        });
                    if r.clicked() {
                        picked = Some(c)
                    }
                    if k % 16 == 15 {
                        ui.end_row()
                    }
                }
            });
        });
    if let Some(c) = picked {
        map.used(c)
    }
    picked
}

impl Editor {
    /// Inserts a character into whichever text editor is open.
    pub fn insert_char(&mut self, c: char) -> bool {
        self.caption_insert(c) || self.label_insert(c)
    }
    pub fn charmap_ui(&mut self, ctx: &Context) {
        if !self.text_tools.charmap.open {
            return;
        }
        let mut open = true;
        let active = self.caption.is_some() || self.labels.edit.is_some();
        let font = self
            .labels
            .edit
            .as_ref()
            .and_then(|e| self.doc.atoms.get(e.atom))
            .and_then(|a| a.label_fmt.font.clone());
        let mut picked = None;
        Window::new("Character Map")
            .open(&mut open)
            .resizable(false)
            .default_pos(ctx.screen_rect().right_top() + vec2(-470., 120.))
            .show(ctx, |ui| {
                if !active {
                    ui.small("Open a caption or an atom label to insert characters.");
                }
                ui.add_enabled_ui(active, |ui| {
                    picked = grid(ui, &mut self.text_tools.charmap, font.as_deref())
                });
            });
        if let Some(c) = picked {
            self.insert_char(c);
        }
        self.text_tools.charmap.open = open;
    }
}
