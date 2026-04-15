# Getting Started with Claude Code (Coming from VSCopilot)

A reference guide for this repo, tailored to someone familiar with Haiku/Sonnet/Opus in VSCopilot.

---

## 1. Model Selection

Yes — you can still choose between models. Type `/model` in the chat to switch interactively.

| Model | ID | Best for |
|---|---|---|
| Haiku 4.5 | `claude-haiku-4-5-20251001` | Quick lookups, simple edits, fast iteration |
| Sonnet 4.6 | `claude-sonnet-4-6` | Daily coding, most tasks |
| Opus 4.6 | `claude-opus-4-6` | Complex reasoning, architecture decisions, hard bugs |

You can also toggle **Fast Mode** (`/fast`) — this uses Opus 4.6 but with faster output streaming.

---

## 2. Pricing Model (vs. VSCopilot)

VSCopilot gave you a **request count** budget (e.g. 100 Opus / 300 Sonnet / 1000 Haiku per month).

Claude Code ($30 USD/month Max plan) is **token-based**:
- No hard cap on the *number* of requests
- Usage is measured by tokens consumed (input prompt + output response)
- Short prompts cost less; long multi-file context costs more
- Opus costs more tokens per request than Sonnet or Haiku
- You can check your current usage with `/usage`

In practice: you can use Opus freely without worrying about a "100 requests" ceiling, but very long agentic sessions on Opus will consume your monthly budget faster than quick Haiku queries would.

---

## 3. Key Differences from VSCopilot

### CLAUDE.md — Persistent Project Context
Create `.claude/CLAUDE.md` at the project root. Claude reads it automatically at the start of every session. Use it to store:
- Project overview and architecture
- Coding conventions and preferred libraries
- Build/run instructions
- Things you'd otherwise have to re-explain every session

Run `/init` to auto-generate a starter CLAUDE.md from the current codebase.

### Agentic Tasks (Multi-Step)
Claude Code can plan and execute across multiple files without you steering each step. Example:
> "Refactor the CHM benchmarking scripts to share a common data-loading function, run the tests, and fix any failures."

Claude will read the files, make the edits, run commands, read the output, and iterate — all in one go.

### Slash Commands
Type `/` to see available commands. Most useful ones:

| Command | What it does |
|---|---|
| `/model` | Switch model (Haiku / Sonnet / Opus) |
| `/fast` | Toggle fast output mode |
| `/usage` | Check token consumption |
| `/init` | Generate CLAUDE.md for this project |
| `/compact` | Compress context to free up space |
| `/review` | Review a pull request |
| `/commit` | Create a well-formatted git commit |

### File Editing with Diffs
In the VS Code extension, Claude proposes changes as side-by-side diffs that you accept or reject — no copy-pasting needed.

### @-Mentions for Precise Context
Reference files directly in your prompt:
```
Explain @crown_benchmark_pycrown.py
What does @lidar.py do?
```
Claude reads the file content automatically.

### MCP Servers — External Tool Integration
MCP (Model Context Protocol) lets Claude connect to external tools like GitHub, databases, or custom scripts. Configure via the extension settings or `.claude/settings.json`.

---

## 4. Suggested First Steps

1. **Test model switching** — open a chat, type `/model`, switch to Haiku for a quick question
2. **Generate CLAUDE.md** — type `/init` and let Claude document this repo
3. **Try an agentic task** — ask Claude to do something multi-step (e.g. "read all the benchmark scripts and summarise what each one does")
4. **Check usage** — type `/usage` after a few sessions to understand your token consumption rate

---

## 5. This Repo at a Glance

This repo benchmarks CHM (Canopy Height Model) and tree crown segmentation approaches:

| File | Purpose |
|---|---|
| `chm_benchmark_pdal2.py` | CHM via PDAL (Python) |
| `chm_benchmark_r.R` / `chm_benchmark_r_dem.R` | CHM via lidR (R) |
| `crown_benchmark_pycrown.py` | Crown segmentation via PyCrown (Python) |
| `crown_benchmark_r.R` | Crown segmentation via ForestTools (R) |
| `cals_chm_crowns.py` | End-to-end CHM + crown segmentation for CALS property |
| `performance_comparison.md` | Summary of benchmark results |
| `_pycrown_src/` | PyCrown source (modified, tracked directly in this repo) |
| `data/` / `output/` | Input LiDAR data and outputs (git-ignored) |

Key finding (from git history): PyCrown segmentation is ~50x faster than R with essentially equivalent outputs.
