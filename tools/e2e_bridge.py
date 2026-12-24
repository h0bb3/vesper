"""Checks how the page connects to an AI agent elsewhere: the Connect sheet, and src/bridge.js against a relay that
is played in the page. Needs no network: tools/check_live.py goes through the real relay.

    python tools/e2e_bridge.py [folder for screenshots]
"""
import json
import re
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / 'tools'))
from browser import Browser  # noqa: E402

failures = []

# In place of the browser's WebSocket: it answers as the relay does, and `relay` is its handle for the test.
RELAY = '''
window.WebSocket = class {
  static OPEN = 1;
  constructor(url) {
    Object.assign(this, { url, readyState: 0, heard: [], waiting: new Map() });
    window.relay = this;
    window.sockets = (window.sockets || 0) + 1;
    setTimeout(() => { if (window.relayDown) return this.end(1006); this.readyState = 1; this.onopen(); });
  }
  send(text) {
    const m = JSON.parse(text);
    this.heard.push(m);
    if (m.type === 'hello') this.say(window.relayRefuses ? null : { type: 'ready', version: 'test' });
    if (m.type === 'result') this.waiting.get(m.id)(m);
    if (m.type === 'took' && !window.relayQuiet) this.say({ type: window.relayForgot ? 'gone' : 'go', id: m.id });
  }
  say(m) { if (m) setTimeout(() => this.onmessage && this.onmessage({ data: JSON.stringify(m) })); else this.end(4403, 'this page may not use the bridge'); }
  call(name, args) { const id = this.waiting.size + 1; return new Promise((done) => { this.waiting.set(id, done); this.say({ type: 'call', id, name, arguments: args }); }); }
  end(code, reason = '') { this.readyState = 3; if (this.onclose) this.onclose({ code, reason }); }
  close() { setTimeout(() => this.end(1000)); }
};
Object.defineProperty(navigator, 'clipboard', { value: { writeText: async (t) => { if (window.noCopy) throw Error('denied'); window.copied = t; } } });
Object.defineProperty(navigator, 'wakeLock', { value: { request: async () => { await new Promise((r) => setTimeout(r, 30)); window.locks = (window.locks || 0) + 1; const l = new EventTarget(); l.release = async () => { window.locks--; l.dispatchEvent(new Event('release')); }; return l; } } });
'''


def check(what, got, want=True):
    good = got == want if not callable(want) else want(got)
    print(('ok    ' if good else 'FAIL  ') + what + ('' if good else f'   got {got!r}'))
    if not good:
        failures.append(what)


def main():
    shots = Path(sys.argv[1]) if len(sys.argv) > 1 else None
    with Browser(root=ROOT, size=(390, 844), scale=2, touch=True) as b:
        p = b.page
        p.call('Page.enable')
        p.call('Page.addScriptToEvaluateOnNewDocument', source=RELAY)

        def load(query='?bridge'):
            p.goto('index.html' + query)
            p.wait('window.vesper && vesper.ready && vesper.idle()')

        def shot(name):
            if shots:
                p.screenshot(str(shots / f'{name}.png'))

        def use(tool, **args):
            got = p.js(f'relay.call({json.dumps(tool)}, {json.dumps(args)})')
            first = got['content'][0]
            return first['text'] if got.get('isError') or tool == 'export_molecule' else json.loads(first['text']) if first['type'] == 'text' else first

        status = lambda: p.js('document.querySelector("#sheet .agent-status span").textContent')
        press = lambda act: p.js(f'document.querySelector("#sheet [data-act={act}]").click()')

        load('')
        p.js('localStorage.clear()')
        load('')
        check('a copy on this computer does not offer the relay', p.js('[...document.querySelectorAll(".agent")].every((b) => b.hidden)'))
        load()
        check('nothing is connected before the user asks', p.js('window.sockets'), None)
        shot('phone-start')
        p.tap('#side .agent')
        p.wait('!!document.querySelector("#sheet .agent-status")')
        check('the sheet opens from the button at the side', status(), 'Not connected.')
        shot('phone-connect')
        check('and it still has not connected', p.js('window.sockets'), None)
        press('copy-claude')
        p.wait('document.querySelector("#sheet .agent-status").classList.contains("on")')
        address = re.search(r'https?://\S+', p.js('copied'))[0]
        check('copying the command for Claude Code connects the page', p.js('copied'), f'claude mcp add --transport http --scope user vesper {address}')
        check('the address ends in a code that cannot be guessed', address, lambda a: re.fullmatch(r'https://vibedit\.app/Vesper/mcp/[\w-]{24}', a))
        check('the code block shows the same command', p.js('document.querySelector("#sheet .code pre").textContent === copied'))
        press('copy-codex')
        check('the command for Codex', p.js('copied'), f'codex mcp add vesper --url {address}')
        press('copy-address')
        check('the address alone', p.js('copied'), address)
        press('copy-message')
        check('the note for an agent holds the address', p.js('copied'), lambda t: address in t and 'MCP server' in t)
        check('copying again does not connect again', p.js('sockets'), 1)
        p.wait('window.locks > 0')
        check('the screen is kept on', p.js('locks'), 1)
        check('the button says that it copied', p.js('document.querySelector("#sheet [data-act=copy-message]").textContent'), 'Copied')
        p.js('noCopy = true')
        press('copy-message')
        check('what the browser would not copy can be selected', p.js('document.querySelector("#sheet .steps pre").textContent === copied'))
        p.js('noCopy = false')
        press('copy-message')
        shot('phone-connected')

        hello = p.js('relay.heard[0]')
        check('the page names its code and its tools', [hello['type'], address.endswith('/' + hello['code']), len(hello['tools'])], ['hello', True, 13])
        texts = json.dumps(hello['tools'])
        check('files on this computer are not offered', ['this computer' in texts, '"path"' in texts, '"file"' in texts], [False, False, False])
        check('the relay takes the tools', all(re.fullmatch(r'[a-z][a-z0-9_]{0,63}', t['name']) and len(t['description']) <= 4000 and t['inputSchema']['type'] == 'object' for t in hello['tools']))

        p.js('relay.say({ type: "seen" })')
        p.wait('document.querySelector("#sheet .agent-status").textContent.includes("looked in")')
        got = use('load_molecule', name='Caffeine')
        check('an agent brings up a molecule', [got['formula'], p.js('vesper.formulaText(vesper.state.mol)')], ['C₈H₁₀N₄O₂', 'C₈H₁₀N₄O₂'])
        check('and the sheet makes way for it', p.js('document.querySelector("#sheet").hidden'))
        shot('phone-caffeine')
        got = use('take_picture')
        check('a picture is a picture', [got['type'], got['mimeType'], got['data'][:5]], ['image', 'image/png', 'iVBOR'])
        check('text comes as it is', use('export_molecule', format='smiles'), lambda t: t.count('N') + t.count('n') == 4)
        check('a refusal says why', use('edit_molecule', edits=[{'action': 'remove', 'atom': 99}]), lambda t: t.startswith('Edit 1 (remove) could not be done'))
        both = p.js('Promise.all([relay.call("load_molecule", { name: "Water" }), relay.call("get_molecule", {})]).then((r) => r.map((x) => JSON.parse(x.content[0].text).formula))')
        check('commands are done in the order they came', both, ['H₂O', 'H₂O'])
        check('a tool that is not there', use('nonsense'), 'There is no tool called nonsense')
        n = p.js('vesper.state.history.length')
        p.js('relayForgot = true; relay.call("load_molecule", { name: "Benzene" }); 1')
        p.wait('relay.heard.at(-1).type === "took"')
        time.sleep(0.5)
        p.js('relayForgot = false')
        check('a command that the relay has given up is not done', [use('get_molecule')['formula'], p.js('vesper.state.history.length')], ['H₂O', n])

        load()
        p.wait('window.relay && relay.heard.length')
        check('a page that is loaded again connects again, at the same address', p.js('relay.heard[0].code'), hello['code'])
        p.js('relayDown = true; relay.end(1006)')
        p.wait('sockets > 2')
        p.js('relayDown = false')
        p.wait('relay.readyState === 1 && relay.heard.length > 0')
        check('a connection that is lost comes back', use('get_molecule')['formula'], 'H₂O')

        p.tap('#menu')
        p.js('document.querySelector("#sheet [data-act=connect]").click()')
        p.wait('!!document.querySelector("#sheet .agent-status")')
        n = p.js('sockets')
        p.js('relay.say({ type: "replaced" }); setTimeout(() => relay.end(4409, "replaced by another tab"), 20)')
        p.wait('document.querySelector("#sheet .agent-status").classList.contains("off")')
        time.sleep(1.5)             # a second try would have come by now
        check('another page with the same address takes over', [status(), p.js('sockets')], ['The agent now works in another Vesper page with the same address.', n])
        press('toggle')
        p.wait('document.querySelector("#sheet .agent-status").classList.contains("on")')
        n = p.js('vesper.state.history.length')
        p.js('relayQuiet = true; relay.call("load_molecule", { name: "Benzene" }); 1')
        p.wait('relay.heard.at(-1).type === "took"')
        press('renew')
        p.js('relayQuiet = false')
        p.wait('relay.readyState === 1 && relay.heard.length > 0')
        check('what waited at the old address is not done', [use('get_molecule')['formula'], p.js('vesper.state.history.length')], ['H₂O', n])
        check('and is not counted at the new one', p.js('document.querySelector("#sheet .agent-status span").textContent'), lambda t: '(1 so far)' in t)
        check('a new address has a new code', p.js('relay.heard[0].code'), lambda c: c != hello['code'] and len(c) == 24)
        press('toggle')
        check('and Disconnect ends it', [status(), p.js('locks')], ['Not connected.', 0])
        press('toggle')
        p.wait('document.querySelector("#sheet .agent-status").classList.contains("on")')
        p.js('localStorage.setItem("vesper.agent.code", JSON.stringify("made_in_another_page_1234")); dispatchEvent(new StorageEvent("storage", { key: "vesper.agent.code" }))')
        check('a new address made in another page ends the old one here too', [status(), p.js('document.querySelector("#sheet .code pre").textContent').split('/')[-1]],
              ['This browser has a new address, made in another Vesper page.', 'made_in_another_page_1234'])
        n = p.js('sockets')
        p.js('relayRefuses = true')
        press('toggle')
        p.wait('document.querySelector("#sheet .agent-status").textContent.includes("refused")')
        time.sleep(1.5)
        check('a refusal is told and not tried again', [status(), p.js('sockets')], ['The bridge refused the connection: this page may not use the bridge.', n + 1])
        check('and the button offers to connect', p.js('document.querySelector("#sheet [data-act=toggle]").textContent'), 'Connect')
        errors = [e for e in p.errors() if 'goatcounter' not in e]
        check('no errors in the console', errors, [])
        check('nothing is wider than the phone', p.js('document.querySelector("#sheet-body").scrollWidth <= document.querySelector("#sheet-body").clientWidth'))
        if shots:
            for name, size, theme in (('desktop', (1280, 800), 'dark'), ('landscape', (844, 390), 'light')):
                p.js(f'localStorage.setItem("vesper.settings", JSON.stringify({{ theme: "{theme}" }}))')
                p.call('Emulation.setDeviceMetricsOverride', width=size[0], height=size[1], deviceScaleFactor=1, mobile=False)
                load()
                p.js('[...document.querySelectorAll(".agent")].find((b) => b.offsetWidth).click()')
                p.wait('!!document.querySelector("#sheet .agent-status")')
                shot(name + '-connect')
                press('toggle')
                p.js('document.querySelector("#sheet-close").click()')
                p.wait('vesper.idle()')
                shot(name)
    print(f'{len(failures)} failed' if failures else 'all passed')
    sys.exit(1 if failures else 0)


if __name__ == '__main__':
    sys.stdout.reconfigure(encoding='utf-8')
    main()
