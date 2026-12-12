'use strict';

const Molecule = (() => {
  const separation = 0.76;
  const left = -separation;
  const right = separation;
  const orbitals = {
    '1sg': { label: '1σ<sub>g</sub>', occupancy: 2, family: 'mo', basis: '1s', phase: 1, text: 'Core bonding combination of the two 1s orbitals.' },
    '1su': { label: '1σ<sub>u</sub>*', occupancy: 2, family: 'mo', basis: '1s', phase: -1, text: 'Core antibonding combination with a node between nuclei.' },
    '2sg': { label: '2σ<sub>g</sub>', occupancy: 2, family: 'mo', basis: '2s', phase: 1, text: 'Valence σ bonding combination, mainly from 2s orbitals.' },
    '2su': { label: '2σ<sub>u</sub>*', occupancy: 2, family: 'mo', basis: '2s', phase: -1, text: 'Valence σ antibonding combination, mainly from 2s orbitals.' },
    '1puy': { label: '1π<sub>u</sub>(y)', occupancy: 2, family: 'mo', basis: '2py', phase: 1, text: 'π bonding orbital with a nodal plane through the bond axis.' },
    '1puz': { label: '1π<sub>u</sub>(z)', occupancy: 2, family: 'mo', basis: '2pz', phase: 1, text: 'The perpendicular π bonding partner, degenerate with 1πᵤ(y).' },
    '3sg': { label: '3σ<sub>g</sub>', occupancy: 2, family: 'mo', basis: '2px', phase: -1, mixes2s: true, badge: 'HOMO', text: '2s–2p mixing raises 3σg above 1πᵤ. NBO analysis at RMPW1PW91/6-311G(2df) gives about 30% 2s character.' },
    '1pgy': { label: '1π<sub>g</sub>*(y)', occupancy: 0, family: 'mo', basis: '2py', phase: -1, badge: 'LUMO pair', text: 'π antibonding orbital with a node between the nuclei.' },
    '1pgz': { label: '1π<sub>g</sub>*(z)', occupancy: 0, family: 'mo', basis: '2pz', phase: -1, badge: 'LUMO pair', text: 'The perpendicular π antibonding partner, degenerate with 1πg*(y).' },
    '3su': { label: '3σ<sub>u</sub>*', occupancy: 0, family: 'mo', basis: '2px', phase: 1, text: 'σ antibonding combination of 2p orbitals along the bond axis.' },
    '1s': { label: '1s', family: 'ao', basis: '1s', text: 'Spherical core orbital of an isolated nitrogen atom.' },
    '2s': { label: '2s', family: 'ao', basis: '2s', text: 'Spherical valence orbital with one radial node.' },
    '2px': { label: '2p<sub>x</sub>', family: 'ao', basis: '2px', text: 'Atomic p orbital oriented along the molecular bond axis.' },
    '2py': { label: '2p<sub>y</sub>', family: 'ao', basis: '2py', text: 'Atomic p orbital oriented perpendicular to the molecular bond axis.' },
    '2pz': { label: '2p<sub>z</sub>', family: 'ao', basis: '2pz', text: 'Atomic p orbital perpendicular to both the x and y axes.' },
  };
  const levels = [['3su'], ['1pgy', '1pgz'], ['3sg'], ['1puy', '1puz'], ['2su'], ['2sg'], ['1su'], ['1sg']];
  const positive = [0.24, 0.88, 0.81];
  const negative = [0.66, 0.49, 1.0];

  function atomic(basis, x, y, z) {
    const r2 = x * x + y * y + z * z;
    if (basis === '1s') return Math.exp(-2.2 * Math.sqrt(r2));
    if (basis === '2s') return (1 - 3.0 * Math.sqrt(r2)) * Math.exp(-2.45 * Math.sqrt(r2));
    const component = basis === '2px' ? x : basis === '2py' ? y : z;
    return component * Math.exp(-0.95 * r2);
  }

  function fieldFor(orbital) {
    const { basis, family, phase, mixes2s } = orbital;
    if (family === 'ao') return (x, y, z) => atomic(basis, x, y, z);
    const combination = (x, y, z) => atomic(basis, x - left, y, z) + phase * atomic(basis, x - right, y, z);
    if (!mixes2s) return combination;
    // The model basis functions have arbitrary normalization. This coefficient shapes the surface.
    return (x, y, z) => combination(x, y, z) + .6 * (atomic('2s', x - left, y, z) + atomic('2s', x - right, y, z));
  }

  function triangle(vertices, a, b, c) {
    const u = b.slice(0, 3).map((v, i) => v - a[i]);
    const v = c.slice(0, 3).map((value, i) => value - a[i]);
    const normal = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]];
    const winding = normal.reduce((dot, value, i) => dot + value * (a[i + 3] + b[i + 3] + c[i + 3]), 0);
    if (winding >= 0) vertices.push(...a, ...b, ...c);
    else vertices.push(...a, ...c, ...b);
  }

  function isosurface(field, sign, threshold) {
    const vertices = [];
    const step = 0.143;
    const counts = [44, 30, 30];
    const origin = counts.map(axis => -axis * step / 2);
    const corners = [[0,0,0], [1,0,0], [1,1,0], [0,1,0], [0,0,1], [1,0,1], [1,1,1], [0,1,1]];
    const tetrahedra = [[0,5,1,6], [0,1,2,6], [0,2,3,6], [0,3,7,6], [0,7,4,6], [0,4,5,6]];
    const nx = counts[0] + 1;
    const ny = counts[1] + 1;
    const index = (x, y, z) => x + nx * (y + ny * z);
    const samples = new Float32Array(nx * ny * (counts[2] + 1));
    for (let z = 0; z <= counts[2]; z++) {
      for (let y = 0; y <= counts[1]; y++) {
        for (let x = 0; x <= counts[0]; x++) {
          samples[index(x, y, z)] = sign * field(origin[0] + x * step, origin[1] + y * step, origin[2] + z * step);
        }
      }
    }
    for (let z = 0; z < counts[2]; z++) {
      for (let y = 0; y < counts[1]; y++) {
        for (let x = 0; x < counts[0]; x++) {
          const values = corners.map(([dx, dy, dz]) => samples[index(x + dx, y + dy, z + dz)]);
          if (values.every(value => value < threshold) || values.every(value => value >= threshold)) continue;
          const base = [x, y, z].map((value, i) => origin[i] + value * step);
          const edges = new Map();
          const point = (a, b) => {
            const key = 8 * Math.min(a, b) + Math.max(a, b);
            if (edges.has(key)) return edges.get(key);
            const fraction = (threshold - values[a]) / (values[b] - values[a]);
            const xyz = base.map((value, i) => value + step * (corners[a][i] + fraction * (corners[b][i] - corners[a][i])));
            const [px, py, pz] = xyz;
            const d = 0.003;
            const normal = [field(px - d, py, pz) - field(px + d, py, pz), field(px, py - d, pz) - field(px, py + d, pz), field(px, py, pz - d) - field(px, py, pz + d)];
            const length = Math.hypot(...normal) || 1;
            const vertex = xyz.concat(normal.map(value => sign * value / length));
            edges.set(key, vertex);
            return vertex;
          };
          for (const tetra of tetrahedra) {
            const inside = tetra.filter(i => values[i] >= threshold);
            const outside = tetra.filter(i => values[i] < threshold);
            if (!inside.length || !outside.length) continue;
            if (inside.length === 2) {
              const [a, b] = inside;
              const [c, d] = outside;
              triangle(vertices, point(a, c), point(a, d), point(b, c));
              triangle(vertices, point(a, d), point(b, d), point(b, c));
            } else {
              const single = inside.length === 1 ? inside : outside;
              const triple = inside.length === 1 ? outside : inside;
              triangle(vertices, ...triple.map(i => point(single[0], i)));
            }
          }
        }
      }
    }
    return vertices;
  }

  function sphere(center, radius) {
    const vertices = [];
    const point = (i, j) => {
      const lat = i * Math.PI / 16;
      const lon = j * 2 * Math.PI / 28;
      const normal = [Math.cos(lat), Math.sin(lat) * Math.cos(lon), Math.sin(lat) * Math.sin(lon)];
      return [center + radius * normal[0], radius * normal[1], radius * normal[2], ...normal];
    };
    for (let i = 0; i < 16; i++) for (let j = 0; j < 28; j++) {
      triangle(vertices, point(i, j), point(i + 1, j), point(i, j + 1));
      triangle(vertices, point(i + 1, j), point(i + 1, j + 1), point(i, j + 1));
    }
    return vertices;
  }

  function bonds() {
    const vertices = [];
    for (let line = -1; line <= 1; line++) {
      const point = (x, i) => {
        const angle = i * 2 * Math.PI / 12;
        const y = Math.cos(angle);
        const z = Math.sin(angle);
        return [x, line * 0.084 + y * 0.024, z * 0.024, 0, y, z];
      };
      for (let i = 0; i < 12; i++) {
        triangle(vertices, point(left, i), point(right, i), point(left, i + 1));
        triangle(vertices, point(right, i), point(right, i + 1), point(left, i + 1));
      }
    }
    return vertices;
  }

  function createViewer(canvas, axesCanvas) {
    const gl = canvas.getContext('webgl', { antialias: true, alpha: true, preserveDrawingBuffer: true });
    if (!gl) return createFallbackViewer(canvas, axesCanvas);
    function shader(type, source) {
      const result = gl.createShader(type);
      gl.shaderSource(result, source);
      gl.compileShader(result);
      if (!gl.getShaderParameter(result, gl.COMPILE_STATUS)) throw new Error(gl.getShaderInfoLog(result));
      return result;
    }
    const program = gl.createProgram();
    gl.attachShader(program, shader(gl.VERTEX_SHADER, `
      attribute vec3 position;
      attribute vec3 normal;
      uniform vec2 yaw;
      uniform vec2 pitch;
      uniform vec2 scale;
      varying vec3 viewNormal;
      varying vec3 viewPosition;
      vec3 transform(vec3 v) {
        float back = -v.x * yaw.y + v.z * yaw.x;
        return vec3(v.x * yaw.x + v.z * yaw.y, v.y * pitch.x - back * pitch.y, v.y * pitch.y + back * pitch.x);
      }
      void main() {
        viewPosition = transform(position);
        viewNormal = transform(normal);
        float perspective = 1.0 - viewPosition.z * .065;
        gl_Position = vec4(viewPosition.xy * scale, -viewPosition.z * .22, perspective);
      }
    `));
    gl.attachShader(program, shader(gl.FRAGMENT_SHADER, `
      precision mediump float;
      uniform vec4 material;
      varying vec3 viewNormal;
      varying vec3 viewPosition;
      void main() {
        vec3 n = normalize(viewNormal);
        vec3 key = normalize(vec3(-.43,.66,.75));
        vec3 fill = normalize(vec3(.78,-.38,.40));
        float diffuse = max(dot(n,key),0.0);
        float bounce = max(dot(n,fill),0.0);
        vec3 eye = normalize(vec3(0.0,0.0,14.0) - viewPosition);
        float spec = pow(max(dot(n,normalize(key + eye)),0.0),25.0);
        float rim = pow(1.0 - max(0.0,dot(n,eye)),2.3);
        vec3 rgb = material.rgb * (.25 + .76*diffuse + .19*bounce + .27*rim) + vec3(.36,.43,.47) * spec;
        gl_FragColor = vec4(rgb, material.a);
      }
    `));
    gl.linkProgram(program);
    if (!gl.getProgramParameter(program, gl.LINK_STATUS)) throw new Error(gl.getProgramInfoLog(program));
    gl.useProgram(program);
    gl.enable(gl.DEPTH_TEST);
    gl.enable(gl.CULL_FACE);
    gl.blendFunc(gl.SRC_ALPHA, gl.ONE_MINUS_SRC_ALPHA);
    const position = gl.getAttribLocation(program, 'position');
    const normal = gl.getAttribLocation(program, 'normal');
    const uniforms = Object.fromEntries(['yaw', 'pitch', 'scale', 'material'].map(key => [key, gl.getUniformLocation(program, key)]));
    gl.enableVertexAttribArray(position);
    gl.enableVertexAttribArray(normal);
    function mesh(vertices, color) {
      const buffer = gl.createBuffer();
      gl.bindBuffer(gl.ARRAY_BUFFER, buffer);
      gl.bufferData(gl.ARRAY_BUFFER, new Float32Array(vertices), gl.STATIC_DRAW);
      return { buffer, count: vertices.length / 6, color };
    }
    function drawMesh(part) {
      gl.uniform4fv(uniforms.material, part.color);
      gl.bindBuffer(gl.ARRAY_BUFFER, part.buffer);
      gl.vertexAttribPointer(position, 3, gl.FLOAT, false, 24, 0);
      gl.vertexAttribPointer(normal, 3, gl.FLOAT, false, 24, 12);
      gl.drawArrays(gl.TRIANGLES, 0, part.count);
    }
    const atoms = [mesh(sphere(left, 0.176), [.56, .75, 1, 1]), mesh(sphere(right, 0.176), [.56, .75, 1, 1]), mesh(bonds(), [.64, .73, .88, 1])];
    const atom = mesh(sphere(0, 0.176), [.56, .75, 1, 1]);
    const cache = new Map();
    const view = attachInteractions(canvas, draw);
    let current = '3sg';
    let showSurface = true;
    let showAtoms = true;
    function draw() {
      fitCanvas(canvas);
      gl.viewport(0, 0, canvas.width, canvas.height);
      gl.clearColor(0, 0, 0, 0);
      gl.clear(gl.COLOR_BUFFER_BIT | gl.DEPTH_BUFFER_BIT);
      const [cosYaw, sinYaw, cosPitch, sinPitch] = view.rotation();
      gl.uniform2f(uniforms.yaw, cosYaw, sinYaw);
      gl.uniform2f(uniforms.pitch, cosPitch, sinPitch);
      const scale = Math.min(canvas.height * .28, canvas.width * .205) * view.zoom;
      gl.uniform2f(uniforms.scale, 2 * scale / canvas.width, 2 * scale / canvas.height);
      if (showAtoms) {
        if (orbitals[current].family === 'mo') atoms.forEach(drawMesh);
        else drawMesh(atom);
      }
      if (showSurface) {
        if (!cache.has(current)) {
          const orbital = orbitals[current];
          const field = fieldFor(orbital);
          const threshold = orbital.basis === '1s' ? .12 : orbital.basis === '2s' ? .078 : .115;
          cache.set(current, [mesh(isosurface(field, 1, threshold), [...positive, .83]), mesh(isosurface(field, -1, threshold), [...negative, .83])]);
        }
        gl.enable(gl.BLEND);
        gl.depthMask(false);
        cache.get(current).forEach(drawMesh);
        gl.depthMask(true);
        gl.disable(gl.BLEND);
      }
      drawAxes(axesCanvas, view);
    }
    return {
      update(key, surface, structure) { current = key; showSurface = surface; showAtoms = structure; draw(); },
      reset: view.reset,
      spin: view.spin,
      redraw: draw,
    };
  }

  function fitCanvas(canvas) {
    const deviceScale = Math.min(2, window.devicePixelRatio || 1);
    const width = Math.max(1, Math.round(canvas.clientWidth * deviceScale));
    const height = Math.max(1, Math.round(canvas.clientHeight * deviceScale));
    if (canvas.width !== width || canvas.height !== height) { canvas.width = width; canvas.height = height; }
  }

  function attachInteractions(canvas, draw) {
    const view = {
      yaw: -.42, pitch: -.29, zoom: 1,
      rotation() { return [Math.cos(this.yaw), Math.sin(this.yaw), Math.cos(this.pitch), Math.sin(this.pitch)]; },
      project([x, y, z]) {
        const [cy, sy, cp, sp] = this.rotation();
        const back = -x * sy + z * cy;
        return [x * cy + z * sy, y * cp - back * sp, y * sp + back * cp];
      },
    };
    let pointer = null;
    let last = 0;
    let animation = 0;
    function zoom(factor) { view.zoom = Math.max(.52, Math.min(3, view.zoom * factor)); draw(); }
    canvas.addEventListener('pointerdown', event => {
      if (event.button !== 0 || pointer) return;
      pointer = { id: event.pointerId, x: event.clientX, y: event.clientY };
      canvas.setPointerCapture(event.pointerId);
    });
    canvas.addEventListener('pointermove', event => {
      if (pointer?.id !== event.pointerId) return;
      view.yaw += (event.clientX - pointer.x) * .012;
      view.pitch += (event.clientY - pointer.y) * .012;
      pointer.x = event.clientX;
      pointer.y = event.clientY;
      draw();
    });
    canvas.addEventListener('lostpointercapture', () => { pointer = null; });
    canvas.addEventListener('wheel', event => { event.preventDefault(); zoom(Math.exp(-event.deltaY * .001)); }, { passive: false });
    canvas.addEventListener('keydown', event => {
      const moves = { ArrowLeft: [-.12, 0], ArrowRight: [.12, 0], ArrowUp: [0, -.12], ArrowDown: [0, .12] };
      if (moves[event.key]) {
        event.preventDefault();
        view.yaw += moves[event.key][0];
        view.pitch += moves[event.key][1];
        draw();
      } else if (['+', '=', '-'].includes(event.key)) {
        event.preventDefault();
        zoom(event.key === '-' ? .90 : 1.11);
      }
    });
    new ResizeObserver(draw).observe(canvas);
    view.reset = () => { view.yaw = -.42; view.pitch = -.29; view.zoom = 1; draw(); };
    function animate(now) {
      if (last && !pointer) view.yaw += Math.min(45, now - last) * .00048;
      last = now;
      draw();
      animation = requestAnimationFrame(animate);
    }
    view.spin = enabled => {
      cancelAnimationFrame(animation);
      last = 0;
      if (enabled) animation = requestAnimationFrame(animate);
    };
    return view;
  }

  function drawAxes(canvas, view) {
    const context = canvas.getContext('2d');
    context.clearRect(0, 0, 132, 132);
    const axes = [[1, 0, 0, '#82e6cb', 'x'], [0, 1, 0, '#a795ff', 'y'], [0, 0, 1, '#8babd3', 'z']];
    context.font = '17px Consolas, monospace';
    context.textAlign = 'center';
    context.textBaseline = 'middle';
    axes.map(([x, y, z, color, label]) => ({ xyz: view.project([x, y, z]), color, label })).sort((a, b) => a.xyz[2] - b.xyz[2]).forEach(({ xyz, color, label }) => {
      const [x, y] = xyz;
      context.strokeStyle = color;
      context.fillStyle = color;
      context.lineWidth = 2;
      context.beginPath(); context.moveTo(60, 73); context.lineTo(60 + x * 37, 73 - y * 37); context.stroke();
      context.fillText(label, 60 + x * 49, 73 - y * 49);
    });
    context.fillStyle = '#d2ddee';
    context.beginPath(); context.arc(60, 73, 3, 0, 2 * Math.PI); context.fill();
  }

  function createFallbackViewer(canvas, axesCanvas) {
    const ctx = canvas.getContext('2d');
    const view = attachInteractions(canvas, draw);
    let current = '3sg';
    let showSurface = true;
    let showAtoms = true;
    const cache = new Map();
    function draw() {
      if (!ctx) return;
      fitCanvas(canvas);
      ctx.clearRect(0, 0, canvas.width, canvas.height);
      const orbital = orbitals[current];
      const scale = Math.min(canvas.height * .28, canvas.width * .205) * view.zoom;
      const faces = [];
      const project = xyz => {
        const [x, y, z] = view.project(xyz);
        const size = scale / (1 - z * .065);
        return [canvas.width / 2 + x * size, canvas.height / 2 - y * size, z];
      };
      function addFaces(mesh, color, alpha) {
        for (let i = 0; i < mesh.length; i += 18) {
          const normal = view.project(mesh.slice(i + 3, i + 6));
          if (normal[2] < 0) continue;
          const a = project(mesh.slice(i, i + 3));
          const b = project(mesh.slice(i + 6, i + 9));
          const c = project(mesh.slice(i + 12, i + 15));
          const light = .36 + .72 * Math.max(0, -.43 * normal[0] + .61 * normal[1] + .67 * normal[2]);
          faces.push({ a, b, c, z: (a[2] + b[2] + c[2]) / 3, color: `rgba(${color.map(value => Math.round(Math.min(1, value * light) * 255)).join(',')},${alpha})` });
        }
      }
      if (!cache.has('atoms')) cache.set('atoms', [...sphere(left, .176), ...sphere(right, .176), ...bonds()]);
      if (!cache.has('atom')) cache.set('atom', sphere(0, .176));
      if (showAtoms) addFaces(cache.get(orbital.family === 'mo' ? 'atoms' : 'atom'), [.56, .75, 1], 1);
      if (showSurface) {
        if (!cache.has(current)) {
          const threshold = orbital.basis === '1s' ? .12 : orbital.basis === '2s' ? .078 : .115;
          cache.set(current, [isosurface(fieldFor(orbital), 1, threshold), isosurface(fieldFor(orbital), -1, threshold)]);
        }
        const [plus, minus] = cache.get(current);
        addFaces(plus, positive, .9);
        addFaces(minus, negative, .9);
      }
      faces.sort((a, b) => a.z - b.z);
      for (const face of faces) {
        ctx.fillStyle = face.color;
        ctx.strokeStyle = face.color;
        ctx.lineWidth = .55;
        ctx.beginPath(); ctx.moveTo(...face.a.slice(0, 2)); ctx.lineTo(...face.b.slice(0, 2)); ctx.lineTo(...face.c.slice(0, 2)); ctx.closePath(); ctx.fill(); ctx.stroke();
      }
      drawAxes(axesCanvas, view);
    }
    return { update(key, surface, structure) { current = key; showSurface = surface; showAtoms = structure; draw(); }, reset: view.reset, spin: view.spin, redraw: draw };
  }

  return { orbitals, levels, createViewer, fitCanvas };
})();
