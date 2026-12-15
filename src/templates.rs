use crate::{
    editor::{Editor, Tool},
    files::Result,
    model::*,
};
use eframe::egui::*;
use std::{fs, path::PathBuf};

const BUILTINS: &[(&str, &str)] = &[
    ("Me", "*C"),
    ("Et", "*CC"),
    ("iPr", "*C(C)C"),
    ("tBu", "*C(C)(C)C"),
    ("Ac", "*C(=O)C"),
    ("Ph", "*c1ccccc1"),
    ("Bn", "*Cc1ccccc1"),
    ("OMe", "*OC"),
    ("OEt", "*OCC"),
    ("CF3", "*C(F)(F)F"),
    ("CO2Me", "*C(=O)OC"),
    ("CN", "*C#N"),
    ("NO2", "*[N+](=O)[O-]"),
    ("Pyridine", "n1ccccc1"),
    ("Furan", "o1cccc1"),
    ("Thiophene", "s1cccc1"),
    ("Pyrrole", "[nH]1cccc1"),
    ("Piperidine", "N1CCCCC1"),
    ("Morpholine", "O1CCNCC1"),
    ("Naphthalene", "c1ccc2ccccc2c1"),
];

#[derive(Default)]
pub struct Library {
    pub open: bool,
    pub query: String,
    pub files: Vec<PathBuf>,
    pub active: Doc,
    pub name: String,
}
impl Library {
    pub fn refresh(&mut self) {
        let folder=std::env::var_os("CHEMDRAW_NICKNAMES").map(PathBuf::from).unwrap_or_else(||PathBuf::from(r"C:\ProgramData\RevvitySignalsSoftware\ChemDrawApplications\ChemDraw\ChemDraw Items\Nicknames"));
        self.files = fs::read_dir(folder)
            .into_iter()
            .flatten()
            .flatten()
            .map(|e| e.path())
            .filter(|p| {
                p.extension()
                    .is_some_and(|s| s.eq_ignore_ascii_case("cdxml"))
            })
            .collect();
        self.files.sort()
    }
    pub fn builtin(name: &str) -> Result<Doc> {
        let s = BUILTINS
            .iter()
            .find(|x| x.0 == name)
            .ok_or("Unknown fragment")?
            .1;
        Doc::from_smiles(s)
    }
}
impl Doc {
    pub fn stamp(&mut self, template: &Doc, p: Vec2, q: Vec2) -> Vec<usize> {
        let base = self.atoms.len();
        let star = template.atoms.iter().position(|a| a.e == "*");
        let anchor = self.near(p, 12.);
        let mut skip = None;
        let (lo, hi) = template.bounds();
        let mut origin = (lo + hi) * 0.5;
        let mut dest = p;
        let mut angle = 0.;
        if let Some(star) = star {
            origin = template.atoms[star].p;
            if let Some(edge) = template.bonds.iter().find(|b| b.0 == star || b.1 == star) {
                let v = template.atoms[edge.0 + edge.1 - star].p - origin;
                if let Some(i) = anchor {
                    skip = Some(star);
                    dest = self.atoms[i].p;
                    angle = if (q - p).length() > 8. {
                        (q - p).angle()
                    } else {
                        (self.extend(dest) - dest).angle()
                    };
                    angle -= v.angle();
                } else if (q - p).length() > 8. {
                    angle = (q - p).angle() - v.angle()
                }
            }
        } else if (q - p).length() > 8. {
            angle = (q - p).angle()
        }
        let mut ids = vec![];
        for (j, a) in template.atoms.iter().enumerate() {
            if skip == Some(j) {
                ids.push(anchor.unwrap());
                continue;
            }
            let i = self.add(dest + emath::Rot2::from_angle(angle) * (a.p - origin), &a.e);
            self.atoms[i].q = a.q;
            ids.push(i)
        }
        for &Bond(a, b, k) in &template.bonds {
            self.link(ids[a], ids[b], k)
        }
        (base..self.atoms.len()).collect()
    }
}
impl Editor {
    pub fn library_ui(&mut self, ctx: &Context) {
        if !self.library.open {
            return;
        }
        let mut open = true;
        Window::new("Structure templates").open(&mut open).default_width(330.).show(ctx,|ui|{
ui.add(TextEdit::singleline(&mut self.library.query).hint_text("Find a fragment"));
ui.small("Choose a template, then click to place it. Drag to rotate. Attach * to an existing atom.");
let query=self.library.query.to_lowercase();let mut choice=None;
ui.strong("Built in");
ui.horizontal_wrapped(|ui|{for &(name,_) in BUILTINS{if name.to_lowercase().contains(&query)&&ui.button(name).clicked(){choice=Some((name.to_string(),Library::builtin(name)))}}});
ui.separator();ui.strong(format!("Local CDXML nicknames ({})",self.library.files.len()));
ScrollArea::vertical().max_height(220.).show(ui,|ui|{
for path in &self.library.files{let Some(name)=path.file_stem().and_then(|s|s.to_str())else{continue};
if name.to_lowercase().contains(&query)&&ui.selectable_label(false,name).clicked(){
choice=Some((name.to_string(),fs::read_to_string(path).map_err(|e|e.to_string()).and_then(|s|Doc::parse(&s,"cdxml"))))}}
});
if let Some((name,res))=choice{match res{Ok(d) if !d.atoms.is_empty()&&d.notes.is_empty()&&d.arrows.is_empty()=>{self.library.name=name;self.library.active=d;self.tool=Tool::Template;self.library.open=false;self.selected.clear()},
Ok(_)=>self.error=Some("Expected a molecular fragment".into()),Err(e)=>self.error=Some(e)}}
});
        self.library.open &= open
    }
}
