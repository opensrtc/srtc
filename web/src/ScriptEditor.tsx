// The script console's editor: CodeMirror with Python highlighting and
// completion of the srtc package, of the script's own names and of names from
// the viewer's session. What is offered is decided in scriptComplete.ts; this
// file only connects it to the editor.
import { useEffect, useRef } from "react";
import { basicSetup, EditorView } from "codemirror";
import { EditorState, Prec } from "@codemirror/state";
import { keymap } from "@codemirror/view";
import { indentWithTab } from "@codemirror/commands";
import { HighlightStyle, indentUnit, syntaxHighlighting, syntaxTree } from "@codemirror/language";
import { python, pythonLanguage } from "@codemirror/lang-python";
import type { Completion, CompletionContext, CompletionResult } from "@codemirror/autocomplete";
import { tags as t } from "@lezer/highlight";
import {
  completionsAt,
  stringOffers,
  type Offer,
  type Offers,
  type PackageApi,
  type SessionNames,
} from "./scriptComplete";

interface Props {
  value: string;
  onChange: (text: string) => void;
  /** Ctrl+Enter / Cmd+Enter. */
  onRun: () => void;
  api: PackageApi;
  names: SessionNames;
}

// Colours chosen against the panel's dark background (#0b0e13).
const highlight = HighlightStyle.define([
  { tag: [t.keyword, t.controlKeyword, t.operatorKeyword, t.definitionKeyword, t.moduleKeyword], color: "#c792ea" },
  { tag: [t.string, t.special(t.string)], color: "#98c379" },
  { tag: [t.number, t.bool, t.null], color: "#f2a86b" },
  { tag: [t.comment, t.lineComment, t.blockComment], color: "#6b7a8c", fontStyle: "italic" },
  { tag: [t.function(t.variableName), t.function(t.propertyName)], color: "#82b1ff" },
  { tag: [t.definition(t.variableName), t.function(t.definition(t.variableName))], color: "#82b1ff" },
  { tag: [t.className, t.definition(t.className), t.typeName], color: "#ffd580" },
  { tag: [t.propertyName], color: "#9ccfd8" },
  { tag: [t.self, t.atom, t.special(t.variableName)], color: "#f07178" },
  { tag: [t.operator, t.punctuation, t.bracket], color: "#9aa7b4" },
  { tag: t.meta, color: "#ffd580" },
]);

const theme = EditorView.theme(
  {
    "&": {
      color: "var(--text)",
      backgroundColor: "#0b0e13",
      border: "1px solid var(--panel-border)",
      borderRadius: "6px",
      fontSize: "12px",
      height: "100%",
    },
    "&.cm-focused": { outline: "none", borderColor: "var(--accent)" },
    ".cm-scroller": {
      fontFamily: 'ui-monospace, SFMono-Regular, Menlo, Consolas, "Liberation Mono", monospace',
      lineHeight: "1.45",
    },
    ".cm-content": { caretColor: "var(--text)" },
    ".cm-cursor": { borderLeftColor: "var(--text)" },
    ".cm-gutters": { backgroundColor: "#0b0e13", color: "#4d5a6b", border: "none" },
    ".cm-activeLine": { backgroundColor: "rgba(78, 161, 255, 0.06)" },
    ".cm-activeLineGutter": { backgroundColor: "transparent", color: "#9aa7b4" },
    "&.cm-focused > .cm-scroller > .cm-selectionLayer .cm-selectionBackground, .cm-selectionBackground, ::selection":
      { backgroundColor: "rgba(78, 161, 255, 0.28)" },
    ".cm-matchingBracket": { backgroundColor: "rgba(78, 161, 255, 0.25)", outline: "none" },
    ".cm-tooltip": {
      backgroundColor: "#141a22",
      color: "var(--text)",
      border: "1px solid var(--panel-border)",
      borderRadius: "6px",
    },
    ".cm-tooltip-autocomplete > ul": { fontFamily: "inherit", maxHeight: "16em" },
    ".cm-tooltip-autocomplete > ul > li": { padding: "2px 6px" },
    ".cm-tooltip-autocomplete > ul > li[aria-selected]": { backgroundColor: "#24405f", color: "var(--text)" },
    ".cm-completionDetail": { color: "#8b98a9", fontStyle: "normal", marginLeft: "0.8em" },
    ".cm-completionInfo": { maxWidth: "34em", whiteSpace: "pre-wrap", padding: "6px 8px", lineHeight: "1.4" },
    ".cm-panels": { backgroundColor: "#141a22", color: "var(--text)" },
    ".cm-textfield, .cm-button": {
      backgroundColor: "#0b0e13",
      color: "var(--text)",
      border: "1px solid var(--panel-border)",
      backgroundImage: "none",
    },
  },
  { dark: true },
);

// CodeMirror's names for the icon beside a completion.
const ICON: Record<Offer["kind"], string> = {
  class: "class",
  function: "function",
  method: "method",
  property: "property",
  module: "namespace",
  variable: "variable",
  keyword: "property",
  text: "text",
};

function toResult(pos: number, got: Offers | null, boost: number): CompletionResult | null {
  if (!got) return null;
  return {
    from: pos - got.replace,
    options: got.offers.map(
      (o): Completion => ({ label: o.label, type: ICON[o.kind], detail: o.detail, info: o.info, apply: o.apply, boost }),
    ),
    validFor: /^[A-Za-z_0-9]*=?$/,
  };
}

export function ScriptEditor({ value, onChange, onRun, api, names }: Props) {
  const host = useRef<HTMLDivElement>(null);
  const view = useRef<EditorView | null>(null);
  // The editor is built once; what it reads later comes through these.
  const live = useRef({ onChange, onRun, api, names });
  live.current = { onChange, onRun, api, names };

  useEffect(() => {
    if (!host.current) return;
    const complete = (ctx: CompletionContext): CompletionResult | null => {
      const { api, names } = live.current;
      const doc = ctx.state.doc;
      const node = syntaxTree(ctx.state).resolveInner(ctx.pos, -1);
      if (node.name === "Comment") return null;
      if (node.name === "String" || node.parent?.name === "FormatString") {
        const str = node.name === "String" ? node : node.parent!;
        const quote = /^[A-Za-z]*("""|'''|"|')/.exec(doc.sliceString(str.from, Math.min(str.to, str.from + 8)));
        if (!quote || ctx.pos < str.from + quote[0].length) return null;
        const typed = doc.sliceString(str.from + quote[0].length, ctx.pos);
        const lead = doc.sliceString(Math.max(0, str.from - 200), str.from);
        const got = stringOffers(typed, lead, names);
        // Inside os.environ[" the list opens by itself; elsewhere only on typing.
        return got && (typed || ctx.explicit || got.offers[0]?.label.startsWith("SRTC_")) ? toResult(ctx.pos, got, 0) : null;
      }
      const line = doc.lineAt(ctx.pos);
      // A call's arguments may run over a few lines.
      const before = doc.sliceString(Math.max(0, line.from - 1500), ctx.pos);
      const got = completionsAt(before, doc.toString(), api);
      if (!got) return null;
      if (got.replace === 0 && !ctx.explicit && !/[.(,]\s*$/.test(before)) return null;
      return toResult(ctx.pos, got, 2);
    };

    const v = new EditorView({
      parent: host.current,
      state: EditorState.create({
        doc: value,
        extensions: [
          // Before the defaults, so Ctrl+Enter runs instead of opening a line.
          Prec.highest(
            keymap.of([
              {
                key: "Mod-Enter",
                run: () => {
                  live.current.onRun();
                  return true;
                },
              },
            ]),
          ),
          basicSetup,
          keymap.of([indentWithTab]),
          indentUnit.of("    "),
          EditorState.tabSize.of(4),
          python(),
          pythonLanguage.data.of({ autocomplete: complete }),
          syntaxHighlighting(highlight),
          theme,
          EditorView.contentAttributes.of({ "aria-label": "Python script", spellcheck: "false" }),
          EditorView.updateListener.of((u) => {
            if (u.docChanged) live.current.onChange(u.state.doc.toString());
          }),
        ],
      }),
    });
    view.current = v;
    return () => {
      v.destroy();
      view.current = null;
    };
    // Built once: `value` is only the starting text here.
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, []);

  // Text replaced from outside (Open file, Example).
  useEffect(() => {
    const v = view.current;
    if (v && value !== v.state.doc.toString()) {
      v.dispatch({ changes: { from: 0, to: v.state.doc.length, insert: value } });
    }
  }, [value]);

  return <div className="script-editor" ref={host} />;
}

export default ScriptEditor;
