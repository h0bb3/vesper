// A very small test runner for the browser: test(name, fn), and a few ways to say what should hold.
export const results = [];
export const notes = [];

export async function test(name, fn) {
  try {
    await fn();
    results.push({ name, ok: true });
  } catch (e) {
    results.push({ name, ok: false, error: String((e && e.stack) || e) });
  }
}

export function ok(value, what = 'expected something true') {
  if (!value) throw new Error(what);
}

export function equal(a, b, what = '') {
  if (JSON.stringify(a) !== JSON.stringify(b)) throw new Error(`${what}: ${JSON.stringify(a)} is not ${JSON.stringify(b)}`);
}

export function near(a, b, tolerance, what = '') {
  if (!(Math.abs(a - b) <= tolerance)) throw new Error(`${what}: ${(+a).toFixed(4)} is not within ${tolerance} of ${b}`);
}

/** Something worth reading in the output, without being a test. */
export function note(text) {
  notes.push(text);
}
