// Lets an AI agent anywhere work in this page, without a copy of Vesper on its computer. It is done as in CoreCAD
// (github.com/h0bb3/corecad, src/api/bridge.js), over the same relay:
//
//   the agent  --MCP over HTTPS-->  vibedit.app/Vesper/mcp/<code>  <--WebSocket--  this page
//
// Nothing can connect to a page in a browser, so the page connects out and names a code, and the agent is given the
// address that ends in the same code. The code is made here, from 144 random bits: it is the key to this page's
// commands, and to nothing else. It is kept in this browser, so that the agent's address goes on working, until
// "New address" replaces it. Nothing is sent anywhere until the user connects.

const RELAY = 'wss://vibedit.app/Vesper/ws';
const RETRY = [1, 2, 5, 10, 30, 60];            // seconds
const LARGEST = 7.5e6;                          // the relay takes messages of up to 8 MiB
const AWAKE = 10 * 60e3;                        // how long the screen is kept on after a sign of the user or the agent
const FRESH = 4000;                             // how old the relay's word that a command is still wanted may be

const INSTRUCTIONS = 'Vesper is a 3D molecular model kit in the user\'s browser. These tools drive the page the user is looking at: '
  + 'load_molecule brings up a molecule by name, SMILES or formula, edit_molecule builds and changes it, and get_molecule reads '
  + 'what is there, also what the user has built by hand. The user sees every step, and undo takes back changes to the molecule. If a tool says that no tab is '
  + 'connected, or does not answer, ask the user to bring Vesper to the front: a phone stops pages that are not on the screen.';

/** The relay; `?bridge=ws://localhost:…` names one on this computer, for development and tests. */
function relayUrl() {
  const given = new URLSearchParams(location.search).get('bridge') || '';
  return /^ws:\/\/(localhost|127\.0\.0\.1)(:\d+)?\//.test(given) ? given : RELAY;
}

const newCode = () => btoa(String.fromCharCode(...crypto.getRandomValues(new Uint8Array(18)))).replace(/\+/g, '-').replace(/\//g, '_');

/** What a command answered, as the content of an MCP tool result. */
function toContent({ result, error }) {
  if (error != null) return { isError: true, content: [{ type: 'text', text: error }] };
  if (result.image) return { content: [{ type: 'image', data: result.image, mimeType: 'image/png' }] };
  return { content: [{ type: 'text', text: result.text ?? JSON.stringify(result) }] };
}

/** `run` does a command (createAgent in agent.js); `onChange(state)` hears all news. */
export function createBridge({ run, tools, store, onChange }) {
  const url = relayUrl();
  let code = store.get('agent.code', '') || newCode();
  let ws = null, letGo = () => {}, wanted = false, tries = 0, timer = 0, awakeUntil = 0, lock = null, locking = false;
  const state = { status: 'off', note: '', seen: null, last: null, calls: 0, busy: 0 };
  store.set('agent.code', code);

  const view = () => ({ ...state, address: url.replace(/^ws/, 'http').replace(/\/ws$/, '/mcp/') + code });
  const changed = () => onChange(view());

  /** A phone that lies beside the computer puts out its screen, and the page with it: not while an agent is at work. */
  async function stayAwake(more = true) {
    if (more) awakeUntil = Date.now() + AWAKE;
    if (lock || locking || document.hidden || !wanted || Date.now() > awakeUntil) return;
    locking = true;
    try {
      const mine = lock = await navigator.wakeLock.request('screen');
      mine.addEventListener('release', () => { if (lock === mine) lock = null; });
      const check = () => { if (lock === mine) { if (wanted && Date.now() < awakeUntil) setTimeout(check, 30e3); else mine.release(); } };
      check();
    } catch (e) { /* the browser has none, or the battery is low */ }
    locking = false;
  }

  function open() {
    clearTimeout(timer);
    state.status = tries ? 'retrying' : 'connecting';
    changed();
    const socket = ws = new WebSocket(url);
    const say = (m) => { if (socket.readyState === WebSocket.OPEN) socket.send(JSON.stringify(m)); };

    // A command may wait here longer than the agent waits for it: behind others, or in a phone that slept. The agent has
    // then been told that it failed, and may have asked again. So, when its turn has come, the relay is asked whether it
    // is still wanted (took: go or gone), and asked once more when the answer itself was slept away.
    const asked = new Map();
    const mayStart = async (id) => {
      while (socket === ws) {
        const at = Date.now();
        const go = await new Promise((done) => { asked.set(id, done); say({ type: 'took', id, ask: true }); });
        if (!go || Date.now() - at < FRESH) return go && socket === ws;
      }
      return false;
    };
    letGo = () => { for (const done of asked.values()) done(false); asked.clear(); };
    const mine = letGo;
    socket.onopen = () => say({ type: 'hello', code, app: 'vesper', instructions: INSTRUCTIONS, tools: tools.map(({ name, description, inputSchema }) => ({ name, description, inputSchema })) });
    socket.onmessage = async (e) => {
      if (socket !== ws) return;
      const m = JSON.parse(e.data);
      if (m.type === 'ready') {
        tries = 0;
        state.status = 'on'; state.note = '';
        stayAwake(false);
      } else if (m.type === 'seen') { state.seen = new Date(); stayAwake(); }
      else if (m.type === 'go' || m.type === 'gone') {
        const done = asked.get(m.id);
        asked.delete(m.id);
        if (done) done(m.type === 'go');
        return;
      } else if (m.type === 'replaced') { wanted = false; state.note = 'The agent now works in another Vesper page with the same address.'; }
      else if (m.type === 'call') {
        stayAwake();
        state.busy++;
        changed();
        const done = await run(m.name, m.arguments || {}, () => mayStart(m.id));
        state.busy--;
        if (done && socket === ws) {
          let answer = toContent(done);
          if (JSON.stringify(answer).length > LARGEST) answer = toContent({ error: 'The answer is too large to send.' });
          say({ type: 'result', id: m.id, ...answer });
          state.calls++;
          state.seen = new Date();
          state.last = { name: m.name, ok: !answer.isError, at: state.seen };
        }
      }
      changed();
    };
    socket.onclose = (e) => {
      if (socket !== ws) return;
      ws = null;
      mine();
      // 44xx: the relay will not have this page (4408 is only a slow start): trying again does not help
      const refused = e.code >= 4400 && e.code < 4500 && e.code !== 4408;
      if (refused && e.code !== 4409) state.note = `The bridge refused the connection: ${e.reason || 'it did not say why'}.`;
      if (refused) wanted = false;
      if (!wanted) state.status = 'off';
      else {
        const wait = RETRY[Math.min(tries++, RETRY.length - 1)];
        state.status = 'retrying';
        state.note = `The bridge does not answer. Trying again in ${wait} s.`;
        timer = setTimeout(open, wait * 1000);
      }
      changed();
    };
  }

  function drop() {
    const socket = ws;
    ws = null;
    clearTimeout(timer);
    letGo();
    if (socket) socket.close();
  }

  // Another page of this browser got a new address: the old one is to lead nowhere, here too.
  window.addEventListener('storage', () => {
    const now = store.get('agent.code', '');
    if (!now || now === code) return;
    code = now;
    if (wanted) bridge.disconnect('This browser has a new address, made in another Vesper page.');
    else changed();
  });

  // Back from the background, or on the net again: not a minute later, but now.
  const again = () => { if (!document.hidden && wanted) { if (!ws) { tries = 0; open(); } stayAwake(false); } };
  document.addEventListener('visibilitychange', again);
  window.addEventListener('online', again);

  const bridge = {
    get state() { return view(); },
    connect() {
      wanted = true; tries = 0; state.note = '';
      awakeUntil = Date.now() + AWAKE;
      store.set('agent.on', true);
      drop();
      open();
    },
    disconnect(why = '') {
      wanted = false; state.note = why; state.status = 'off';
      if (!why) store.set('agent.on', false);
      drop();
      if (lock) lock.release();
      changed();
    },
    /** A new address: the old one leads nowhere from now on. */
    renew() {
      code = newCode();
      store.set('agent.code', code);
      state.seen = state.last = null; state.calls = 0;
      if (wanted) bridge.connect(); else changed();
    },
  };
  return bridge;
}
