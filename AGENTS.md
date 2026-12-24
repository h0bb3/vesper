# Notes for agents

Vesper is a static page: no build step, no dependencies, no Node. The tools are Python 3, standard library only. What it does and how the code is laid out is in README.md. Everything the user reads (page, README, tool descriptions) is in English.

## Publishing

This is Tobias' own project. The agent that does the work takes it all the way: test, merge to `main`, push. GitHub Pages publishes `main` at <https://h0bb3.github.io/vesper/>. `python tools/check_live.py` checks the published page.

## Tests

`python tools/run_tests.py` runs everything. The parts are independent (`run_tests.py unit`, and each `tools/e2e_*.py`), so they can run at the same time, but each starts a Chrome that draws in software: with six at once `e2e_build.py` has timed out waiting for the energy curve. After a change to `src/pubchem.js`, `src/formats.js` or `fromDrawing`, also run `python tools/check_pubchem.py` (network). There "LOOK" on an example mostly means that PubChem uses another name. PubChem allows five requests a second: do not run two scripts against it at once. Past the limit the page can only say that PubChem could not be reached.

## The MCP server (decided 2026-12-24)

- **A local stdio server, not a relay.** BoardLab and CoreCAD go through a relay on vibedit.app. Vesper needs no server for anything else, so `tools/mcp_server.py` serves the page from the agent's own computer, opens it, and passes commands on. Nothing to deploy, no codes, no Node.
- **The page does the work.** `src/agent.js` calls the same functions as the buttons, so undo, saving and the settled shape are the same for agent and user. Python only carries messages and reads and writes files. A new tool is an entry in `src/agent-tools.json` and a function with the same name in `src/agent.js`.
- Events go to the page over server-sent events and answers come back by POST: both are in every browser and in Python's standard library, WebSocket is not.
- An answer is sent when nothing moves any more. A tab in the background gets no animation frames, so `rest()` steps the page by itself when `document.hidden`.
- The port is fixed (8377) because browser storage belongs to the origin, port included. A second agent at the same time gets a free port. On Windows `allow_reuse_address` must be off, or two servers share one port without an error.
- stdout is the protocol. The server moves it away from file descriptor 1 at the start, since a browser it starts may print there.
- An agent in a session without a desktop (circus on nyx runs in Windows session 0) cannot open a browser that the user sees. The tool then answers with the address to open. To try the opening itself, set `BROWSER` to a script that starts a headless Chrome.

## SMILES, formulas and drawings

- Vesper writes SMILES but does not read them: PubChem does, also for molecules it does not have. For those (and for salts) it sends a flat drawing, and `fromDrawing` in `src/builder.js` makes it 3D.
- Lifting the wedges is not enough: the force field still turned some centres the wrong way. `fromDrawing` therefore reads the hand of each centre from the drawing, checks it after settling, and turns the wrong ones. Checked against PubChem's own 3D shapes for 96 chiral molecules: every centre that the drawing defines came out right.
- PubChem reads "SO4-2" as another formula, but "O4S-2" as sulfate: `fromFormula` sends Hill order.
