# Instructions for AI agents

Read [`README.md`](README.md), [`ORIENTATION.md`](ORIENTATION.md) and
[`AI-USE.md`](AI-USE.md) first. This file is the short version of the rules.

- **Delivery.** Never push to `main`. Push a branch named `claude/<topic>` and let
  the owner open and merge the pull request. Figures for the `output` branch go
  the same way: a `claude/<topic>-figures` branch made from `output`, merged by
  pull request into `output`. Commit as `Claude <claude@anthropic.invalid>`. When a
  session has no push access, deliver a patch bundle instead (a patch for `main`,
  a patch for `output` if there are figures, and an apply-and-push script), as
  the project instructions describe.
- **Before committing markdown:** `npm install --no-save katex mathjax-full` once,
  then
  `PYTHONPATH=src python3 -m wpmwlib.check_md_math docs README.md ORIENTATION.md AI-USE.md AGENTS.md src/README.md`.
  Notebooks: `PYTHONPATH=src python3 -m wpmwlib.check_notebook_math docs/notebooks`.
  Ladder: `PYTHONPATH=src python3 -m wpmwlib.check_abstracts docs/analysis`
  (README entry = the note's title blockquote, word for word) and
  `PYTHONPATH=src python3 -m wpmwlib.check_index docs/analysis` (every labelled
  result and open item has a row in `docs/analysis/INDEX.md`). Only
  `check_md_math` runs in CI.
- **Math in markdown:** GitHub conventions as described in the docstring of
  `src/wpmwlib/check_md_math.py` (inline math in backtick-dollar form, display
  math in fenced `math` blocks). Notebook cells use plain `$...$` and `$$...$$`.
- **Output paths:** write every generated file through
  `wpmwlib.wpmw_utils.output_path` (and `docs_path` for the `output` branch). No
  hardcoded paths, no `shutil.copy2`. Run demos as
  `WPMW_OUTPUT=<dir> PYTHONPATH=src python3 -u src/<demo>.py`.
- **Never commit:** copyrighted PDFs (link to arXiv, the publisher or the
  author's page in `references/bibliography.md`), David Cyganski's memos and
  slides unless he and the owner have agreed, personal or admin files, and API
  tokens (Kaggle's included).
- **The ladder.** Each note in `docs/analysis/` has a theorem prefix no other
  note uses (see `docs/analysis/INDEX.md`), repeats its README abstract under its
  title, and says in its §0 what it inherits, settles, corrects and leaves open.
  Each note has a companion demo in `src/` whose captured output is quoted in the
  note. A note that starts or continues a branch of the analysis (a line that
  goes back to the source documents with a different reading of the quantum
  Liouville equation, as step 27 does) says so in §0 and keeps, for as long as
  it can, a table relating its objects to those of the other representations.
- **Words.** Follow [`docs/GLOSSARY.md`](docs/GLOSSARY.md) and the traps in
  `ORIENTATION.md` §9. In particular: a positon or negaton is a world of sign
  +1 or −1, not a hole or an antiparticle; sea pairs are ionised and
  recombined, not emitted or absorbed; say "unpaired world", not "body".
- **Symbols.** Follow [`docs/NOTATION.md`](docs/NOTATION.md): half-chord
  $`Y`$ with ends at $`X \pm Y`$, $`\omega = \sum dq^i\wedge dp_i`$, and the
  other conventions of its §1. A note that introduces a symbol used outside
  itself, or a new sense of an existing one, adds it there in the same commit.
- **Claims about source documents** (David Cyganski's memos and slides, and
  published papers) are interpretations. Say which document and which
  statement, and do not present a summary as verified fact about it.
- **Proved, then exact, then numerical** (adopted 8 December 2026, following
  `billpage/oziewicz`). What a note relies on and what follows from definitions
  is proved in Lean (below) where that is practical, stated as generally as it
  holds, with its reading said in words. Computer algebra (SymPy, Sage, FriCAS,
  Maple) is for quick checks before a proof, exploration, examples, side
  conditions and large expansions; say which system. Mark anything numerical as
  numerical, with the commit (and patch, for a Kaggle run) it came from. A
  derivation or review by Claude is a proposal until one of these checks
  confirms it, and a decision about the ontology is the owner's.
- **SymPy** checks live in the demos and run anywhere, CI included.
- **Maple 2022, SageMath 10.10 and FriCAS 1.4.0 are available** on the owner's
  server: in a chat started from the Claude desktop app, through the
  `run_maple`, `run_sage` and `run_fricas` tools (skills `research:maple`,
  `research:sage`, `research:fricas`). Keep such a script in `src/` (`*.mpl`,
  `*.sage`, `*.input`), print a summary line it can be judged by (`CHECKS n`,
  `FAILURES []`), and record the system's version and the date of the run with
  the result. CI cannot run them.
- **Lean 4.36.0 with Mathlib v4.36.0** is available on the same server, through
  the `run_lean` and `lean_build` tools (skill `research:lean`). Proofs live in
  the `lean/` project (pins in `lean-toolchain`, `lakefile.toml`,
  `lake-manifest.json`; never run `lake update`). `lean_build` sees only pushed
  branches. A theorem is a recorded result only when `lean_build` of the pushed
  commit returns `ok` and `lean/Axioms.lean` shows at most `propext`,
  `Classical.choice` and `Quot.sound`; cite the commit, versions, date and build
  log, and say in words what the Lean statement says and how it maps to the
  claim in the note. CI cannot build Lean.
- **Long runs** (more than about ten minutes, or sweeps) go to Kaggle through
  `wpmwlib.kaggle_batch` with a pinned commit; the owner supplies the API token
  for the session and revokes it afterwards.
- Drop version suffixes from filenames. Code is for verification and graphics
  only.
