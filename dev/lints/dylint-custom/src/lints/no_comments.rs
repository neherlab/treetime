use std::env;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use clippy_utils::diagnostics::span_lint_and_sugg;
use rustc_ast::{
    self as ast, AttrKind, Attribute, Crate, CRATE_NODE_ID, Item, ItemKind, MetaItemInner, NodeId, TyKind, VariantData,
    VisibilityKind,
};
use rustc_data_structures::fx::{FxHashMap, FxHashSet};
use rustc_data_structures::sync::Lock;
use rustc_errors::Applicability;
use rustc_lexer::{FrontmatterAllowed, TokenKind, strip_shebang, tokenize};
use rustc_lint::{EarlyContext, EarlyLintPass, LintContext as _};
use rustc_span::def_id::LOCAL_CRATE;
use rustc_span::hygiene::{ExpnKind, MacroKind};
use rustc_span::{BytePos, FileName, Ident, SourceFile, Span, Symbol, SyntaxContext, sym};

use crate::config::{Granularity, NoCommentsConfig, RenderSource};

rustc_session::declare_lint! {
    pub NO_COMMENTS,
    Deny,
    "comment in Rust source -- the project keeps explanations in names, types, tests, and the knowledge base"
}

pub type HelpDocs = Arc<Lock<FxHashSet<(BytePos, BytePos)>>>;

#[expect(
    clippy::arc_with_non_send_sync,
    reason = "rustc's Lock is DynSync, and the pass closures that share it must be DynSend and DynSync, which Rc is not"
)]
pub fn new_help_docs() -> HelpDocs {
    Arc::new(Lock::new(FxHashSet::default()))
}

pub struct HelpDocCollector {
    config: NoCommentsConfig,
    help_docs: HelpDocs,
}

impl HelpDocCollector {
    pub fn new(help_docs: HelpDocs) -> Self {
        Self {
            config: dylint_linting::config_or_default("no_comments"),
            help_docs,
        }
    }

    fn record_help_docs(&self, item: &Item, derived: &[String]) {
        let sources = self.matched_sources(item, derived);
        if sources.is_empty() {
            return;
        }
        if sources.iter().any(|source| source.renders.contains(&Granularity::Item)) {
            self.record_doc_block(&item.attrs);
        }
        match &item.kind {
            ItemKind::Struct(_, _, data) => {
                let rendering = sources_rendering(&sources, Granularity::Fields);
                self.record_field_docs(&rendering, data);
            },
            ItemKind::Enum(_, _, def) => {
                for variant in &def.variants {
                    let rendering = sources_rendering(&sources, Granularity::Variants)
                        .into_iter()
                        .filter(|source| !is_skipped(source, &variant.attrs))
                        .collect::<Vec<_>>();
                    if rendering.is_empty() {
                        continue;
                    }
                    self.record_doc_block(&variant.attrs);
                    self.record_field_docs(&rendering, &variant.data);
                }
            },
            ItemKind::Impl(imp) => {
                let rendering = sources_rendering(&sources, Granularity::Methods);
                for assoc in &imp.items {
                    let shown = matches!(assoc.vis.kind, VisibilityKind::Public)
                        && rendering.iter().any(|source| !is_skipped(source, &assoc.attrs));
                    if shown {
                        self.record_doc_block(&assoc.attrs);
                    }
                }
            },
            _ => {},
        }
    }

    fn matched_sources(&self, item: &Item, derived: &[String]) -> Vec<&RenderSource> {
        let attrs = item.attrs.iter().flat_map(attr_views).collect::<Vec<_>>();
        let mut derives = derive_names(&attrs);
        derives.extend_from_slice(derived);
        self.config
            .rendered
            .iter()
            .filter(|source| {
                source.derives.iter().any(|name| derives.contains(name))
                    || attrs.iter().any(|view| source.attrs.contains(&view.path))
            })
            .collect()
    }

    fn record_field_docs(&self, rendering: &[&RenderSource], data: &VariantData) {
        if rendering.is_empty() {
            return;
        }
        let fields = match data {
            VariantData::Struct { fields, .. } | VariantData::Tuple(fields, _) => fields.as_slice(),
            VariantData::Unit(_) => &[],
        };
        for field in fields {
            if rendering.iter().any(|source| !is_skipped(source, &field.attrs)) {
                self.record_doc_block(&field.attrs);
            }
        }
    }

    fn record_doc_block(&self, attrs: &[Attribute]) {
        let mut help = self.help_docs.lock();
        for attr in attrs.iter().filter(|attr| attr.doc_str().is_some()) {
            help.insert((attr.span.lo(), attr.span.hi()));
            if let AttrKind::Normal(normal) = &attr.kind {
                let comment = normal.item.path.span;
                help.insert((comment.lo(), comment.hi()));
            }
        }
    }
}

rustc_session::impl_lint_pass!(HelpDocCollector => []);

impl EarlyLintPass for HelpDocCollector {
    fn check_crate(&mut self, _cx: &EarlyContext<'_>, _krate: &Crate) {
        self.help_docs.lock().clear();
    }

    fn check_item(&mut self, _cx: &EarlyContext<'_>, item: &Item) {
        self.record_help_docs(item, &[]);
    }
}

pub struct ExpandedHelpDocCollector {
    collector: HelpDocCollector,
    modules: Vec<NodeId>,
    generated: Vec<(TypeKey, Item)>,
    derived: FxHashMap<TypeKey, Vec<String>>,
}

impl ExpandedHelpDocCollector {
    pub fn new(help_docs: HelpDocs) -> Self {
        Self {
            collector: HelpDocCollector::new(help_docs),
            modules: Vec::new(),
            generated: Vec::new(),
            derived: FxHashMap::default(),
        }
    }

    fn type_key(&self, ident: Ident) -> TypeKey {
        TypeKey {
            module: self.modules.last().copied().unwrap_or(CRATE_NODE_ID),
            name: ident.name,
            ctxt: ident.span.ctxt(),
        }
    }
}

rustc_session::impl_lint_pass!(ExpandedHelpDocCollector => []);

impl EarlyLintPass for ExpandedHelpDocCollector {
    fn check_crate(&mut self, _cx: &EarlyContext<'_>, _krate: &Crate) {
        self.modules.clear();
        self.generated.clear();
        self.derived.clear();
    }

    fn check_item(&mut self, _cx: &EarlyContext<'_>, item: &Item) {
        match &item.kind {
            ItemKind::Mod(..) => self.modules.push(item.id),
            ItemKind::Struct(ident, ..) | ItemKind::Enum(ident, ..) if item.span.from_expansion() => {
                self.generated.push((self.type_key(*ident), item.clone()));
            },
            ItemKind::Impl(imp) => {
                if let Some((ident, derive)) = derived_impl(item, imp) {
                    self.derived.entry(self.type_key(ident)).or_default().push(derive);
                }
            },
            _ => {},
        }
    }

    fn check_item_post(&mut self, _cx: &EarlyContext<'_>, item: &Item) {
        if matches!(item.kind, ItemKind::Mod(..)) {
            self.modules.pop();
        }
    }

    fn check_crate_post(&mut self, _cx: &EarlyContext<'_>, _krate: &Crate) {
        for (key, item) in &self.generated {
            if let Some(derived) = self.derived.get(key) {
                self.collector.record_help_docs(item, derived);
            }
        }
    }
}

pub struct NoComments {
    config: NoCommentsConfig,
    explicit_docs: Vec<Span>,
    cargo_out_dir: Option<PathBuf>,
    help_docs: HelpDocs,
}

impl NoComments {
    pub fn new(help_docs: HelpDocs) -> Self {
        Self {
            config: dylint_linting::config_or_default("no_comments"),
            explicit_docs: Vec::new(),
            cargo_out_dir: env::var_os("OUT_DIR").map(PathBuf::from),
            help_docs,
        }
    }

    fn check_file(&self, cx: &EarlyContext<'_>, file: &SourceFile) {
        let Some(src) = file.src.as_deref() else {
            return;
        };
        for comment in scan_comments(src, &self.config.allowed_comment_prefixes) {
            if comment.kept {
                continue;
            }
            let lo = file.start_pos + BytePos(comment.start as u32);
            let hi = file.start_pos + BytePos(comment.end as u32);
            if comment.doc && self.help_docs.lock().contains(&(lo, hi)) {
                continue;
            }
            report(cx, deletion_span(file, src, comment.start, comment.end), comment.doc);
        }
    }
}

rustc_session::impl_lint_pass!(NoComments => [NO_COMMENTS]);

impl EarlyLintPass for NoComments {
    fn check_crate(&mut self, _cx: &EarlyContext<'_>, _krate: &Crate) {
        self.explicit_docs.clear();
    }

    fn check_attribute(&mut self, _cx: &EarlyContext<'_>, attr: &Attribute) {
        if attr.has_name(sym::doc)
            && !attr.is_doc_comment()
            && attr.value_str().is_some()
            && !attr.span.from_expansion()
        {
            self.explicit_docs.push(attr.span);
        }
    }

    fn check_crate_post(&mut self, cx: &EarlyContext<'_>, _krate: &Crate) {
        let source_map = cx.sess().source_map();
        let files = source_map
            .files()
            .iter()
            .filter(|file| file.cnum == LOCAL_CRATE)
            .filter(|file| match &file.name {
                FileName::Real(name) => name
                    .local_path()
                    .is_some_and(|path| is_checked_path(path, self.cargo_out_dir.as_deref())),
                _ => false,
            })
            .cloned()
            .collect::<Vec<_>>();
        for file in &files {
            self.check_file(cx, file);
        }
        for span in &self.explicit_docs {
            let file = source_map.lookup_source_file(span.lo());
            if self.help_docs.lock().contains(&(span.lo(), span.hi())) {
                continue;
            }
            let Some(src) = file.src.as_deref() else {
                continue;
            };
            let start = (span.lo() - file.start_pos).0 as usize;
            let end = (span.hi() - file.start_pos).0 as usize;
            report(cx, deletion_span(&file, src, start, end), true);
        }
    }
}

#[derive(Clone, Copy, PartialEq, Eq, Hash)]
struct TypeKey {
    module: NodeId,
    name: Symbol,
    ctxt: SyntaxContext,
}

fn derived_impl(item: &Item, imp: &ast::Impl) -> Option<(Ident, String)> {
    imp.of_trait.as_ref()?;
    let ExpnKind::Macro(MacroKind::Derive, derive) = item.span.ctxt().outer_expn_data().kind else {
        return None;
    };
    let TyKind::Path(None, path) = &imp.self_ty.kind else {
        return None;
    };
    let ident = path.segments.last()?.ident;
    let derive = derive.as_str().rsplit("::").next()?.to_owned();
    Some((ident, derive))
}

fn scan_comments(src: &str, allowed_prefixes: &[String]) -> Vec<ScannedComment> {
    let mut offset = strip_shebang(src).unwrap_or(0);
    let mut kept_line_end = None;
    let mut comments = Vec::new();
    for token in tokenize(&src[offset..], FrontmatterAllowed::No) {
        let start = offset;
        offset += token.len as usize;
        let (doc, line) = match token.kind {
            TokenKind::LineComment { doc_style } => (doc_style.is_some(), true),
            TokenKind::BlockComment { doc_style, .. } => (doc_style.is_some(), false),
            TokenKind::Whitespace => continue,
            _ => {
                kept_line_end = None;
                continue;
            },
        };
        let continues_kept =
            kept_line_end.is_some_and(|end: usize| src[end..start].matches('\n').count() == 1);
        let kept = !doc && (continues_kept || has_allowed_prefix(&src[start..offset], allowed_prefixes));
        kept_line_end = (kept && line).then_some(offset);
        comments.push(ScannedComment {
            start,
            end: offset,
            doc,
            kept,
        });
    }
    comments
}

fn has_allowed_prefix(text: &str, allowed_prefixes: &[String]) -> bool {
    let inner = comment_inner_text(text);
    allowed_prefixes.iter().any(|prefix| inner.starts_with(prefix.as_str()))
}

struct ScannedComment {
    start: usize,
    end: usize,
    doc: bool,
    kept: bool,
}

fn is_checked_path(path: &Path, cargo_out_dir: Option<&Path>) -> bool {
    let is_rust = path.extension().is_some_and(|ext| ext == "rs");
    let is_generated = cargo_out_dir.is_some_and(|cargo_out_dir| path.starts_with(cargo_out_dir));
    is_rust && !is_generated
}

fn report(cx: &EarlyContext<'_>, delete: Span, doc: bool) {
    let (msg, help) = if doc {
        (
            "doc comment",
            "keep a doc comment only where a configured render source uses it",
        )
    } else {
        (
            "comment",
            "the project keeps no comments; put the fact in a name, a type, a test, or the knowledge base",
        )
    };
    span_lint_and_sugg(
        cx,
        NO_COMMENTS,
        delete,
        msg,
        help,
        String::new(),
        Applicability::MachineApplicable,
    );
}

fn deletion_span(file: &SourceFile, src: &str, start: usize, end: usize) -> Span {
    let (delete_start, delete_end) = deletion_range(src, start, end);
    Span::new(
        file.start_pos + BytePos(delete_start as u32),
        file.start_pos + BytePos(delete_end as u32),
        SyntaxContext::root(),
        None,
    )
}

fn deletion_range(src: &str, start: usize, end: usize) -> (usize, usize) {
    let line_start = src[..start].rfind('\n').map_or(0, |pos| pos + 1);
    if src[line_start..start].trim().is_empty() {
        let rest = &src[end..];
        let newline = if rest.starts_with("\r\n") {
            2
        } else {
            usize::from(rest.starts_with('\n'))
        };
        (line_start, end + newline)
    } else {
        (src[..start].trim_end().len(), end)
    }
}

fn comment_inner_text(text: &str) -> &str {
    let text = text.trim();
    let text = text
        .strip_prefix("/*")
        .map_or(text, |rest| rest.trim_end_matches("*/"));
    text.trim_start_matches('/').trim()
}

/// An attribute as it applies after `cfg_attr` expansion: its path and its
/// argument list. The pre-expansion pass sees `#[cfg_attr(pred, attr, ...)]`
/// unexpanded, so the attributes inside it are taken as present whatever the
/// predicate, because a doc comment that any configuration renders is
/// user-facing.
struct AttrView {
    path: String,
    list: Vec<MetaItemInner>,
}

fn attr_views(attr: &Attribute) -> Vec<AttrView> {
    if attr.has_name(sym::cfg_attr) {
        return attr
            .meta_item_list()
            .into_iter()
            .flatten()
            .skip(1)
            .filter_map(|entry| match entry {
                MetaItemInner::MetaItem(meta) => Some(AttrView {
                    path: path_string(&meta.path),
                    list: meta.meta_item_list().map(<[_]>::to_vec).unwrap_or_default(),
                }),
                MetaItemInner::Lit(_) => None,
            })
            .collect();
    }
    match &attr.kind {
        AttrKind::Normal(normal) => vec![AttrView {
            path: path_string(&normal.item.path),
            list: attr.meta_item_list().map(Vec::from).unwrap_or_default(),
        }],
        AttrKind::DocComment(..) => vec![],
    }
}

fn path_string(path: &ast::Path) -> String {
    path.segments
        .iter()
        .map(|segment| segment.ident.to_string())
        .collect::<Vec<_>>()
        .join("::")
}

fn derive_names(attrs: &[AttrView]) -> Vec<String> {
    attrs
        .iter()
        .filter(|view| view.path == "derive")
        .flat_map(|view| &view.list)
        .filter_map(|entry| match entry {
            MetaItemInner::MetaItem(meta) => meta.path.segments.last().map(|segment| segment.ident.to_string()),
            MetaItemInner::Lit(_) => None,
        })
        .collect()
}

fn sources_rendering<'a>(sources: &[&'a RenderSource], granularity: Granularity) -> Vec<&'a RenderSource> {
    sources
        .iter()
        .copied()
        .filter(|source| source.renders.contains(&granularity))
        .collect()
}

fn is_skipped(source: &RenderSource, attrs: &[Attribute]) -> bool {
    attrs.iter().flat_map(attr_views).any(|view| {
        source.skip_attrs.iter().any(|spec| {
            let (outer, word) = split_spec(spec);
            view.path == outer && word.is_none_or(|word| list_has_word(&view.list, word))
        })
    })
}

fn split_spec(spec: &str) -> (&str, Option<&str>) {
    match spec.split_once('(') {
        Some((outer, rest)) => (outer, Some(rest.trim_end_matches(')'))),
        None => (spec, None),
    }
}

fn list_has_word(list: &[MetaItemInner], word: &str) -> bool {
    list.iter().any(|entry| match entry {
        MetaItemInner::MetaItem(meta) => meta.is_word() && meta.has_name(Symbol::intern(word)),
        MetaItemInner::Lit(_) => false,
    })
}

#[cfg(test)]
mod tests {
    use std::path::Path;

    use dylint_testing::ui::Test;

    use super::{is_checked_path, scan_comments};

    const DYLINT_TOML: &str = r#"
[no_comments]
allowed_comment_prefixes = []

[[no_comments.rendered]]
name = "debug"
derives = ["Debug"]
renders = ["item", "fields", "variants"]
"#;

    fn kept(src: &str) -> Vec<(String, bool)> {
        let prefixes = ["SAFETY:", "TODO", "HACK"].map(str::to_owned);
        scan_comments(src, &prefixes)
            .into_iter()
            .map(|comment| (src[comment.start..comment.end].to_owned(), comment.kept))
            .collect()
    }

    #[test]
    fn test_is_checked_path_rust_source_only() {
        let out_dir = Path::new("/target/debug/build/foo-1/out");
        assert_eq!(
            [true, false, false, false],
            [
                is_checked_path(Path::new("/src/lib.rs"), Some(out_dir)),
                is_checked_path(Path::new("/src/newick.pest"), Some(out_dir)),
                is_checked_path(Path::new("/src/data.json"), None),
                is_checked_path(&out_dir.join("generated.rs"), Some(out_dir)),
            ]
        );
    }

    #[test]
    fn test_scan_comments_keeps_marker_line() {
        assert_eq!(
            vec![("// SAFETY: ascii only".to_owned(), true)],
            kept("let x = 1;\n// SAFETY: ascii only\nunsafe {}\n")
        );
    }

    #[test]
    fn test_scan_comments_rejects_plain_line() {
        assert_eq!(vec![("// explains x".to_owned(), false)], kept("// explains x\nlet x = 1;\n"));
    }

    #[test]
    fn test_scan_comments_keeps_continuation_lines() {
        let src = "  // TODO: enable when fixed\n  // #[case::a(\"a\")] // slow\n  // #[case::b(\"b\")]\nfn f() {}\n";
        assert_eq!(
            vec![
                ("// TODO: enable when fixed".to_owned(), true),
                ("// #[case::a(\"a\")] // slow".to_owned(), true),
                ("// #[case::b(\"b\")]".to_owned(), true),
            ],
            kept(src)
        );
    }

    #[test]
    fn test_scan_comments_blank_line_ends_group() {
        assert_eq!(
            vec![("// HACK: guess".to_owned(), true), ("// unrelated".to_owned(), false)],
            kept("// HACK: guess\n\n// unrelated\n")
        );
    }

    #[test]
    fn test_scan_comments_code_ends_group() {
        assert_eq!(
            vec![("// TODO: x".to_owned(), true), ("// unrelated".to_owned(), false)],
            kept("// TODO: x\nlet y = 2;\n// unrelated\n")
        );
    }

    #[test]
    fn test_scan_comments_trailing_marker_after_code() {
        assert_eq!(vec![("// TODO: slow".to_owned(), true)], kept("let z = 3; // TODO: slow\n"));
    }

    #[test]
    fn test_scan_comments_marker_block_comment() {
        assert_eq!(vec![("/* TODO: x\n y */".to_owned(), true)], kept("/* TODO: x\n y */\n"));
    }

    #[test]
    fn test_scan_comments_doc_comment_not_kept() {
        assert_eq!(
            vec![("/// TODO: x".to_owned(), false), ("// next".to_owned(), false)],
            kept("/// TODO: x\n// next\nfn f() {}\n")
        );
    }

    #[test]
    fn test_scan_comments_doc_after_marker_not_kept() {
        assert_eq!(
            vec![("// TODO: x".to_owned(), true), ("/// doc".to_owned(), false)],
            kept("// TODO: x\n/// doc\nfn f() {}\n")
        );
    }

    #[test]
    fn no_comments_ui() {
        Test::src_base(env!("CARGO_PKG_NAME"), "ui/no_comments")
            .rustc_flags(["--edition=2024"])
            .dylint_toml(DYLINT_TOML)
            .run();
    }
}
