"""An MCP server that lets an AI agent drive Vesper: it serves the page on this computer, opens it in the
browser at the first command, and passes each command on to it. The user sees everything the agent does and
can build along with it.

    claude mcp add --scope user vesper -- python /path/to/vesper/tools/mcp_server.py

The agent speaks JSON-RPC on stdin and stdout. The page listens to /agent/events (server-sent events) and
posts its answers to /agent/answer; src/agent.js is its end, src/agent-tools.json says what the commands take.
Standard library only.
"""
import base64
import itertools
import json
import os
import queue
import select
import sys
import threading
import time
import webbrowser
from functools import partial
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / 'tools'))
from browser import Quiet, Server  # noqa: E402

PORT = 8377                 # the same each time, so that the browser keeps the user's molecules and settings
PROTOCOL = '2025-11-25'     # the newest version of MCP this was written for
TOOLS = json.loads((ROOT / 'src' / 'agent-tools.json').read_text(encoding='utf-8'))
# What this server adds to the page's own tools: files on this computer.
for tool, name, about, more in (
        ('load_molecule', 'file', 'The path of a MOL or SDF file on this computer', ' Or give file.'),
        ('take_picture', 'path', 'A .png file to save on this computer', ' With path it is also saved to that file.'),
        ('export_molecule', 'path', 'A file to save on this computer', ' With path it is saved to that file instead of returned.')):
    t = next(t for t in TOOLS if t['name'] == tool)
    t['inputSchema']['properties'][name] = {'type': 'string', 'description': about}
    t['description'] += more
TITLES = {t['name']: t['title'] for t in TOOLS}
INSTRUCTIONS = (
    'Vesper is a 3D molecular model kit in the user\'s browser. These tools drive the page the user is looking at: '
    'load_molecule brings up a molecule by name, SMILES or formula, edit_molecule builds and changes it, and '
    'get_molecule reads what is there, also what the user has built by hand. The page opens by itself.')


class Tab:
    """A page that listens for commands."""

    def __init__(self, connection):
        self.connection = connection
        self.calls = queue.Queue()

    def open(self):
        """Whether the page is still there: a closed connection reads as an end of file."""
        try:
            return not select.select([self.connection], [], [], 0)[0]
        except (OSError, ValueError):
            return False


class Hub:
    def __init__(self):
        self.tabs, self.waiting = [], {}        # waiting: call id → (the tab, a queue for the answer)
        # from the clock: a page may still answer a call of the server that was here before
        self.ids = itertools.count(int(time.time() * 1000))
        self.lock, self.finding = threading.Lock(), threading.Lock()
        self.url = ''

    def join(self, tab):
        with self.lock:
            self.tabs.append(tab)

    def leave(self, tab):
        with self.lock:
            self.tabs.remove(tab)
            lost = [answer for t, answer in self.waiting.values() if t is tab]
        for answer in lost:
            answer.put({'error': 'The page was closed or reloaded before it had answered. Try again.'})

    def latest(self, seconds):
        end = time.time() + seconds
        while True:
            with self.lock:
                tabs = [t for t in self.tabs if t.open()]
            if tabs or time.time() > end:
                return tabs[-1] if tabs else None
            time.sleep(0.05)

    def tab(self):
        """The page opened last. A page left from before finds its way back in a second or two; else one is opened."""
        with self.finding:
            tab = self.latest(2.5)
            if not tab:
                webbrowser.open(self.url)
                tab = self.latest(30)
        if not tab:
            raise RuntimeError(f'Vesper did not open in a browser. Ask the user to open {self.url}')
        return tab

    def call(self, name, args):
        tab, answer = self.tab(), queue.Queue()
        with self.lock:
            n = next(self.ids)
            self.waiting[n] = (tab, answer)
            here = tab in self.tabs
        try:
            if not here:
                raise RuntimeError('The page was closed. Try again.')
            tab.calls.put({'id': n, 'name': name, 'title': TITLES[name], 'args': args})
            got = answer.get(timeout=120)
        except queue.Empty:
            raise RuntimeError('The page did not answer within two minutes. Try again, or ask the user to look at it.')
        finally:
            with self.lock:
                del self.waiting[n]
        if 'error' in got:
            raise RuntimeError(got['error'])
        return got['result']

    def answered(self, message):
        with self.lock:
            waiting = self.waiting.get(message.pop('id'))
        if waiting:
            waiting[1].put(message)


hub = Hub()


class Handler(Quiet):
    def own(self):
        """Only the page itself may listen and answer, not another site open in the same browser."""
        mine = f'127.0.0.1:{self.server.server_address[1]}'
        if self.headers.get('Host') == mine and self.headers.get('Origin') in (None, f'http://{mine}'):
            return True
        self.send_error(403)
        return False

    def do_GET(self):
        if not self.own():
            return
        if self.path == '/':
            self.send_response(302)
            self.send_header('Location', '/?agent')
            self.end_headers()
        elif self.path == '/agent/events':
            self.events()
        else:
            super().do_GET()

    def events(self):
        tab = Tab(self.connection)
        self.send_response(200)
        self.send_header('Content-Type', 'text/event-stream')
        self.end_headers()
        hub.join(tab)
        try:
            self.wfile.write(b'retry: 1000\n\n')
            while tab.open():
                try:
                    self.wfile.write(f'data: {json.dumps(tab.calls.get(timeout=1))}\n\n'.encode())
                except queue.Empty:
                    pass
        except OSError:
            pass
        finally:
            hub.leave(tab)

    def do_POST(self):
        if not self.own():
            return
        if self.path != '/agent/answer':
            return self.send_error(404)
        hub.answered(json.loads(self.rfile.read(int(self.headers['Content-Length']))))
        self.send_response(204)
        self.end_headers()


class LocalServer(Server):
    allow_reuse_address = os.name != 'nt'       # on Windows it would let two servers share one port


def serve():
    handler = partial(Handler, directory=str(ROOT))
    try:
        server = LocalServer(('127.0.0.1', PORT), handler)
    except OSError:                             # another agent's Vesper has it
        server = LocalServer(('127.0.0.1', 0), handler)
    threading.Thread(target=server.serve_forever, daemon=True).start()
    hub.url = f'http://127.0.0.1:{server.server_address[1]}/?agent'
    print(f'Vesper: {hub.url}', file=sys.stderr, flush=True)


def save(path, data):
    file = Path(path).expanduser().resolve()
    file.write_bytes(data)
    return {'type': 'text', 'text': f'Saved to {file}'}


def use_tool(name, args):
    """Does a tool call, and returns the content of its answer."""
    if name not in TITLES:
        raise RuntimeError(f'There is no tool called {name}')
    path = args.pop('path', None)
    if name == 'load_molecule' and args.get('file'):
        args['mol'] = Path(args.pop('file')).expanduser().read_text(encoding='utf-8', errors='replace')
    result = hub.call(name, args)
    if 'image' in result:
        picture = {'type': 'image', 'data': result['image'], 'mimeType': 'image/png'}
        return [picture, save(path, base64.b64decode(result['image']))] if path else [picture]
    if 'text' in result:
        return [save(path, result['text'].encode())] if path else [{'type': 'text', 'text': result['text']}]
    return [{'type': 'text', 'text': json.dumps(result, ensure_ascii=False)}]


def answer(method, params):
    if method == 'initialize':
        return {
            'protocolVersion': min(params.get('protocolVersion', PROTOCOL), PROTOCOL),
            'capabilities': {'tools': {}},
            'serverInfo': {'name': 'vesper', 'title': 'Vesper', 'version': '1.0.0'},
            'instructions': INSTRUCTIONS,
        }
    if method == 'ping':
        return {}
    if method == 'tools/list':
        return {'tools': TOOLS}
    if method == 'tools/call':
        try:
            return {'content': use_tool(params['name'], dict(params.get('arguments') or {}))}
        except (RuntimeError, OSError) as e:
            return {'content': [{'type': 'text', 'text': str(e)}], 'isError': True}
    return None


def main():
    # The agent's two pipes are kept to this process: a browser started from here would else write into them.
    talk = os.fdopen(os.dup(1), 'w', encoding='utf-8', newline='\n')
    listen = os.fdopen(os.dup(0), 'r', encoding='utf-8')
    os.dup2(2, 1)
    os.dup2(os.open(os.devnull, os.O_RDONLY), 0)
    writing = threading.Lock()

    def reply(message):
        result = answer(message['method'], message.get('params') or {})
        out = {'jsonrpc': '2.0', 'id': message['id']}
        out.update({'error': {'code': -32601, 'message': f"Unknown method {message['method']}"}} if result is None else {'result': result})
        with writing:
            talk.write(json.dumps(out, ensure_ascii=False) + '\n')
            talk.flush()

    serve()
    for line in listen:
        if line.strip():
            message = json.loads(line)
            if 'id' in message and 'method' in message:         # the rest are notifications, which need no answer
                threading.Thread(target=reply, args=(message,), daemon=True).start()


if __name__ == '__main__':
    main()
