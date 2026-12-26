// Draws spheres and cylinders with WebGL2: many copies of two meshes, each copy with its own
// matrix and colours. A second pass draws the back faces a little larger, which gives every atom and
// bond a fine outline, and coloured, thicker outlines for what is selected.

const VERT = `#version 300 es
precision highp float;
layout(location=0) in vec3 aPos;
layout(location=1) in vec3 aNor;
layout(location=2) in vec4 iM0;
layout(location=3) in vec4 iM1;
layout(location=4) in vec4 iM2;
layout(location=5) in vec4 iColor;
layout(location=6) in vec4 iEdge;
uniform mat4 uView, uProj;
uniform float uPass, uPixel;
out vec3 vNormal;
out vec3 vView;
out vec4 vColor;
void main() {
  vec4 p = vec4(aPos, 1.0);
  vec3 world = vec3(dot(iM0, p), dot(iM1, p), dot(iM2, p));
  vec3 c0 = vec3(iM0.x, iM1.x, iM2.x), c1 = vec3(iM0.y, iM1.y, iM2.y), c2 = vec3(iM0.z, iM1.z, iM2.z);
  vec3 n = normalize(cross(c1, c2) * aNor.x + cross(c2, c0) * aNor.y + cross(c0, c1) * aNor.z);
  vec4 view = uView * vec4(world, 1.0);
  vec3 nv = mat3(uView) * n;
  if (uPass > 0.5) {
    view.xy += normalize(nv.xy + vec2(1e-5)) * (iEdge.a * uPixel * -view.z);
    vColor = vec4(iEdge.rgb, 1.0);
  } else {
    vColor = iColor;
  }
  vNormal = nv;
  vView = view.xyz;
  gl_Position = uProj * view;
}`;

const FRAG = `#version 300 es
precision highp float;
in vec3 vNormal;
in vec3 vView;
in vec4 vColor;
uniform float uPass;
uniform vec3 uFog;
uniform vec2 uDepth;
out vec4 outColor;
void main() {
  vec3 col = vColor.rgb;
  if (uPass < 0.5) {
    vec3 n = normalize(vNormal), v = normalize(-vView);
    vec3 l = normalize(vec3(-0.45, 0.65, 0.62));
    float d = dot(n, l);
    float diffuse = max(d, 0.0) * 0.60 + (d * 0.5 + 0.5) * 0.28;
    float shine = pow(max(dot(n, normalize(l + v)), 0.0), 56.0) * 0.26;
    float rim = pow(1.0 - max(dot(n, v), 0.0), 2.5);
    col = col * (0.32 + diffuse) + shine;
    col *= 1.0 - 0.32 * rim;
  }
  float far = clamp((-vView.z - uDepth.x) / max(uDepth.y - uDepth.x, 1e-3), 0.0, 1.0);
  col = mix(col, uFog, far * 0.38);
  outColor = vec4(col, vColor.a);
}`;

const BACK_VERT = `#version 300 es
out vec2 vUv;
void main() {
  vec2 p = vec2(float((gl_VertexID << 1) & 2), float(gl_VertexID & 2));
  vUv = p;
  gl_Position = vec4(p * 2.0 - 1.0, 0.0, 1.0);
}`;

const BACK_FRAG = `#version 300 es
precision highp float;
in vec2 vUv;
uniform vec3 uTop, uBottom;
out vec4 outColor;
void main() {
  float t = smoothstep(0.0, 1.0, vUv.y);
  vec3 c = mix(uBottom, uTop, t);
  // a little noise hides the banding of a slow gradient
  float n = fract(sin(dot(gl_FragCoord.xy, vec2(12.9898, 78.233))) * 43758.5453);
  outColor = vec4(c + (n - 0.5) / 255.0, 1.0);
}`;

/** Floats per copy: three rows of its matrix, colour and opacity, outline colour and width in pixels. */
export const STRIDE = 20;

function icosphere(level) {
  const t = (1 + Math.sqrt(5)) / 2;
  let verts = [[-1, t, 0], [1, t, 0], [-1, -t, 0], [1, -t, 0], [0, -1, t], [0, 1, t], [0, -1, -t], [0, 1, -t], [t, 0, -1], [t, 0, 1], [-t, 0, -1], [-t, 0, 1]];
  let faces = [[0, 11, 5], [0, 5, 1], [0, 1, 7], [0, 7, 10], [0, 10, 11], [1, 5, 9], [5, 11, 4], [11, 10, 2], [10, 7, 6], [7, 1, 8],
    [3, 9, 4], [3, 4, 2], [3, 2, 6], [3, 6, 8], [3, 8, 9], [4, 9, 5], [2, 4, 11], [6, 2, 10], [8, 6, 7], [9, 8, 1]];
  const unit = (v) => { const l = Math.hypot(...v); return [v[0] / l, v[1] / l, v[2] / l]; };
  verts = verts.map(unit);
  for (let s = 0; s < level; s++) {
    const mid = new Map(), next = [];
    const half = (a, b) => {
      const key = a < b ? `${a},${b}` : `${b},${a}`;
      if (!mid.has(key)) { mid.set(key, verts.length); verts.push(unit([verts[a][0] + verts[b][0], verts[a][1] + verts[b][1], verts[a][2] + verts[b][2]])); }
      return mid.get(key);
    };
    for (const [a, b, c] of faces) {
      const ab = half(a, b), bc = half(b, c), ca = half(c, a);
      next.push([a, ab, ca], [b, bc, ab], [c, ca, bc], [ab, bc, ca]);
    }
    faces = next;
  }
  const data = new Float32Array(verts.length * 6);
  verts.forEach((v, i) => data.set([...v, ...v], i * 6));
  return { data, index: new Uint16Array(faces.flat()) };
}

/** Along +y from its base at 0, radius 1, to its point at 1. */
function cone(segments) {
  const data = [], index = [], k = Math.SQRT1_2;
  const ring = (y, r, up, side) => { for (let i = 0; i <= segments; i++) { const a = (i / segments) * 2 * Math.PI, x = Math.cos(a), z = Math.sin(a); data.push(x * r, y, z * r, x * side, up, z * side); } };
  ring(0, 1, k, k); ring(1, 0, k, k); ring(0, 1, -1, 0);
  const n = segments + 1;
  for (let i = 0; i < segments; i++) index.push(i, n + i, i + 1);
  for (let i = 1; i < segments; i++) index.push(2 * n, 2 * n + i, 2 * n + i + 1);
  return { data: new Float32Array(data), index: new Uint16Array(index) };
}

/** Along +y from 0 to 1, radius 1, closed at both ends. */
function cylinder(segments) {
  const data = [], index = [];
  for (let i = 0; i <= segments; i++) {
    const a = (i / segments) * 2 * Math.PI, x = Math.cos(a), z = Math.sin(a);
    data.push(x, 0, z, x, 0, z, x, 1, z, x, 0, z);
  }
  for (let i = 0; i < segments; i++) {
    const p = i * 2;
    index.push(p, p + 1, p + 2, p + 1, p + 3, p + 2);
  }
  for (const [y, ny] of [[0, -1], [1, 1]]) {
    const centre = data.length / 6;
    data.push(0, y, 0, 0, ny, 0);
    for (let i = 0; i <= segments; i++) {
      const a = (i / segments) * 2 * Math.PI;
      data.push(Math.cos(a), y, Math.sin(a), 0, ny, 0);
    }
    for (let i = 0; i < segments; i++) {
      if (ny > 0) index.push(centre, centre + 2 + i, centre + 1 + i);
      else index.push(centre, centre + 1 + i, centre + 2 + i);
    }
  }
  return { data: new Float32Array(data), index: new Uint16Array(index) };
}

export class Renderer {
  constructor(canvas) {
    const gl = canvas.getContext('webgl2', { antialias: true, alpha: false, preserveDrawingBuffer: false, powerPreference: 'high-performance' });
    if (!gl) throw new Error('WebGL2 is not available');
    this.gl = gl;
    this.canvas = canvas;
    this.program = this.link(VERT, FRAG);
    this.back = this.link(BACK_VERT, BACK_FRAG);
    this.meshes = { ball: this.mesh(icosphere(3)), fine: this.mesh(icosphere(4)), rod: this.mesh(cylinder(24)), cone: this.mesh(cone(32)) };
    this.uniforms = {};
    for (const name of ['uView', 'uProj', 'uPass', 'uPixel', 'uFog', 'uDepth']) this.uniforms[name] = gl.getUniformLocation(this.program, name);
    this.uTop = gl.getUniformLocation(this.back, 'uTop');
    this.uBottom = gl.getUniformLocation(this.back, 'uBottom');
    this.empty = gl.createVertexArray();
  }

  link(vs, fs) {
    const gl = this.gl, program = gl.createProgram();
    for (const [type, src] of [[gl.VERTEX_SHADER, vs], [gl.FRAGMENT_SHADER, fs]]) {
      const sh = gl.createShader(type);
      gl.shaderSource(sh, src);
      gl.compileShader(sh);
      if (!gl.getShaderParameter(sh, gl.COMPILE_STATUS)) throw new Error(gl.getShaderInfoLog(sh));
      gl.attachShader(program, sh);
    }
    gl.linkProgram(program);
    if (!gl.getProgramParameter(program, gl.LINK_STATUS)) throw new Error(gl.getProgramInfoLog(program));
    return program;
  }

  mesh({ data, index }) {
    const gl = this.gl, vao = gl.createVertexArray();
    gl.bindVertexArray(vao);
    gl.bindBuffer(gl.ARRAY_BUFFER, gl.createBuffer());
    gl.bufferData(gl.ARRAY_BUFFER, data, gl.STATIC_DRAW);
    gl.enableVertexAttribArray(0); gl.vertexAttribPointer(0, 3, gl.FLOAT, false, 24, 0);
    gl.enableVertexAttribArray(1); gl.vertexAttribPointer(1, 3, gl.FLOAT, false, 24, 12);
    gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER, gl.createBuffer());
    gl.bufferData(gl.ELEMENT_ARRAY_BUFFER, index, gl.STATIC_DRAW);
    const copies = gl.createBuffer();
    gl.bindBuffer(gl.ARRAY_BUFFER, copies);
    for (let k = 0; k < 5; k++) {
      gl.enableVertexAttribArray(2 + k);
      gl.vertexAttribPointer(2 + k, 4, gl.FLOAT, false, STRIDE * 4, k * 16);
      gl.vertexAttribDivisor(2 + k, 1);
    }
    gl.bindVertexArray(null);
    return { vao, copies, count: index.length };
  }

  resize(width, height, ratio) {
    const w = Math.max(1, Math.round(width * ratio)), h = Math.max(1, Math.round(height * ratio));
    if (this.canvas.width !== w || this.canvas.height !== h) { this.canvas.width = w; this.canvas.height = h; }
    this.ratio = ratio;
  }

  batch(mesh, data, count) {
    if (!count) return;
    const gl = this.gl;
    gl.bindVertexArray(mesh.vao);
    gl.bindBuffer(gl.ARRAY_BUFFER, mesh.copies);
    gl.bufferData(gl.ARRAY_BUFFER, data.subarray(0, count * STRIDE), gl.DYNAMIC_DRAW);
    gl.drawElementsInstanced(gl.TRIANGLES, mesh.count, gl.UNSIGNED_SHORT, 0, count);
  }

  /** scene: { view, proj, pixel (what one CSS pixel spans at distance 1), depth: [near, far], top, bottom, fog,
   *           balls, ballCount, rods, rodCount, cones, coneCount (solid),
   *           veilRods, veilRodCount, veilCones, veilConeCount (seen only where something solid is in front), glassBalls, glassBallCount, glassRods, glassRodCount } */
  draw(scene) {
    const gl = this.gl, u = this.uniforms;
    gl.viewport(0, 0, this.canvas.width, this.canvas.height);
    gl.disable(gl.DEPTH_TEST);
    gl.disable(gl.BLEND);
    gl.depthMask(false);
    gl.useProgram(this.back);
    gl.uniform3fv(this.uTop, scene.top);
    gl.uniform3fv(this.uBottom, scene.bottom);
    gl.bindVertexArray(this.empty);
    gl.drawArrays(gl.TRIANGLES, 0, 3);

    gl.depthMask(true);
    gl.clear(gl.DEPTH_BUFFER_BIT);
    gl.enable(gl.DEPTH_TEST);
    gl.depthFunc(gl.LEQUAL);
    gl.enable(gl.CULL_FACE);
    gl.useProgram(this.program);
    gl.uniformMatrix4fv(u.uView, false, scene.view);
    gl.uniformMatrix4fv(u.uProj, false, scene.proj);
    gl.uniform1f(u.uPixel, scene.pixel);
    gl.uniform3fv(u.uFog, scene.fog);
    gl.uniform2fv(u.uDepth, scene.depth);
    const ball = scene.ballCount > 90 ? this.meshes.ball : this.meshes.fine;

    gl.uniform1f(u.uPass, 0);
    gl.cullFace(gl.BACK);
    this.batch(ball, scene.balls, scene.ballCount);
    this.batch(this.meshes.rod, scene.rods, scene.rodCount);
    this.batch(this.meshes.cone, scene.cones, scene.coneCount);
    gl.uniform1f(u.uPass, 1);
    gl.cullFace(gl.FRONT);
    this.batch(ball, scene.balls, scene.ballCount);
    this.batch(this.meshes.rod, scene.rods, scene.rodCount);
    this.batch(this.meshes.cone, scene.cones, scene.coneCount);

    gl.uniform1f(u.uPass, 0);
    gl.cullFace(gl.BACK);
    gl.enable(gl.BLEND);
    gl.blendFunc(gl.SRC_ALPHA, gl.ONE_MINUS_SRC_ALPHA);
    gl.depthMask(false);
    gl.depthFunc(gl.GREATER);
    this.batch(this.meshes.rod, scene.veilRods, scene.veilRodCount);
    this.batch(this.meshes.cone, scene.veilCones, scene.veilConeCount);
    gl.depthFunc(gl.LEQUAL);
    this.batch(this.meshes.rod, scene.glassRods, scene.glassRodCount);
    this.batch(this.meshes.ball, scene.glassBalls, scene.glassBallCount);
    gl.depthMask(true);
    gl.disable(gl.BLEND);
    gl.bindVertexArray(null);
  }
}
