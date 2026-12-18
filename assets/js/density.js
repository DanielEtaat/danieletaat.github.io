// Oblique view of a changing Gaussian mixture. The lobes overlap to
// form new ridges as they change position, height and spread.
(() => {
  const root = document.documentElement;
  if (root.dataset.design !== 'density' && !root.classList.contains('comparing')) return;
  const frame = document.querySelector('.art');
  // With missing or stale CSS, an in-flow canvas would size its own parent.
  // Leave the decoration out until the page can position it behind the bio.
  if (!frame || getComputedStyle(frame).position !== 'absolute') return;
  const motion = matchMedia('(prefers-reduced-motion: reduce)');
  let canvas = document.createElement('canvas');
  frame.append(canvas);

  // Center, spreads, shear, height, then lateral and vertical range,
  // angular speed and starting phase. Near and far ridges evolve separately.
  const hills = [
    [ .028, .40, .118, .126, -.38, .386,  .072, .148, .155, -1.44],
    [ .066, .72, .108, .098,  .39, .312, -.081, .119, .208, -2.02],
    [ .49,  .34, .139, .105,  .46, .31,   .156, .121, .138,   .78],
    [ .893, .26, .099, .124,  .29, .365, -.081, .115, .169,  -.32],
    [ .949, .72, .132, .096, -.35, .361,  .084, .139, .195,  1.06],
    [ .625, .79, .116, .101, -.72, .203, -.138, .108, .153,  -.44],
    [ .079, .17, .069, .078,  .28, .249,  .072, .188, .183,  2.85],
    [ .957, .49, .074, .078, -.27, .249, -.081, .194, .174, -2.89]
  ];
  const peaks = new Float32Array(hills.length*4);
  const widths = new Float32Array(hills.length*2);
  function reshape(time) {
    hills.forEach(([x,z,sx,sz,lean,height,dx,dh,rate,start],i) => {
      const a = rate*time + start;
      const b = .71*a + 1.83*i;
      peaks[4*i] = x + dx * (.8*Math.sin(a) + .2*Math.sin(b));
      peaks[4*i+1] = z;
      peaks[4*i+2] = lean + .19*Math.sin(b);
      peaks[4*i+3] = height + dh * (.82*Math.cos(a) + .18*Math.cos(1.6*a-i));
      widths[2*i] = sx * (1 - .13*Math.cos(a) + .08*Math.sin(b));
      widths[2*i+1] = sz * (1 + .08*Math.cos(b));
    });
  }
  const colors = {
    light: ['#698bb2','#668bb7','#5387b4','#558db2','#679db8','#6aa2b4','#82b4bb'],
    dark: ['#616cf2','#6380fe','#79acff','#81cfff','#bbc8ff','#ffbb89','#ffe7ac']
  };

  // Draw a depth-only mesh first so the closer hills hide dots behind them.
  const vertex = `#version 300 es
    uniform bool mesh;
    uniform vec2 grid, viewport, current;
    uniform float scale;
    const int count = ${hills.length};
    uniform vec4 hill[count];
    uniform vec2 spread[count];
    uniform vec3 palette[7];
    out vec4 ink;
    out vec2 center;
    out float radius;

    // Deterministic jitter, keyed by the point's grid index.
    float noise(inout uint state) {
      state = state * 1664525u + 1013904223u;
      uint bits = (state ^ (state >> 16u)) * 2246822519u;
      return float(bits >> 8u) / 16777216.;
    }
    void main() {
      int id = gl_VertexID;
      int cell = mesh ? id / 6 : id / 3;
      int cols = int(grid.x);
      vec2 uv = vec2(cell % cols, cell / cols);
      uint seed = uint(id) + 47u;
      bool grain = id % 3 != 0;
      if (mesh) {
        const vec2 corners[6] = vec2[6](vec2(0,0),vec2(0,1),vec2(1,0),
                                        vec2(1,0),vec2(0,1),vec2(1,1));
        uv += corners[id % 6];
      } else {
        // Tight rows describe the curvature. Smaller scattered points
        // soften the grid, particularly where it turns away from us.
        float jitter = grain ? 1. : .22;
        uv.x += .5 + (noise(seed)-.5)*jitter;
        uv.y += .5 + (noise(seed)-.5)*jitter;
      }
      uv /= grid;
      if (!mesh) {
        uv.x = 1.14*uv.x + .12*uv.y - .13;
        uv.x += .006*current.x*sin(11.*uv.x + 6.*uv.y);
        float curve = .039*sin(9.*uv.x + 4.*uv.y + .29*current.y)
                    + .012*sin(19.*uv.x - 10.*uv.y + .54*current.x)
                    + .005*cos(31.*uv.x + 11.*uv.y);
        uv.y += curve*sin(3.14159*uv.y);
      }
      float z = uv.y;
      float height = 0.;
      vec2 gradient = vec2(0.);
      for (int i=0; i<count; i++) {
        vec2 d = uv - hill[i].xy;
        d.x -= d.y * hill[i].z;
        d /= spread[i];
        float component = hill[i].w * exp(-.5 * dot(d,d));
        height += component;
        vec2 g = -component * d / spread[i];
        gradient += vec2(g.x,g.y - hill[i].z*g.x);
      }
      float y = .61 + .41*z - .92*height;
      vec2 screen = vec2(uv.x,1.-y);
      gl_Position = vec4(screen * 2. - 1., .96-1.92*z, 1.);
      if (!mesh) {
        gl_Position.z -= .015;
        center = screen * viewport;
        float size = grain ? .38+.34*noise(seed) : .72+.08*noise(seed);
        radius = size * (.73+.54*z) * scale;
        gl_PointSize = ceil(2.*radius + 2.);
        // Light the surface using the local slope of the Gaussian mixture.
        vec3 normal = normalize(vec3(-gradient.x*.52,1.,-gradient.y));
        float light = dot(normal, normalize(vec3(-.74,.7,.38)));
        float tone = clamp(10.3*height + .9*noise(seed) + .42*light, 0., 6.);
        int k = min(5, int(tone));
        vec3 pigment = mix(palette[k],palette[k+1],tone-float(k));
        float haze = smoothstep(0.,.12,z) * (1. - smoothstep(.72,1.,z));
        float facing = smoothstep(-.07,.14,.41-.92*gradient.y);
        float opacity = .61 * (.60+.51*light);
        ink = vec4(pigment, haze * facing * opacity);
      }
    }`;

  const fragment = `#version 300 es
    precision highp float;
    in vec4 ink;
    in vec2 center;
    in float radius;
    out vec4 color;
    void main() {
      float dist = distance(center, gl_FragCoord.xy);
      float alpha = ink.a * (1.-smoothstep(radius-.83, radius+.83, dist));
      color = vec4(ink.rgb * alpha, alpha);
    }`;

  function renderer(gl) {
    const program = gl.createProgram();
    for (const [type, source] of [[gl.VERTEX_SHADER,vertex], [gl.FRAGMENT_SHADER,fragment]]) {
      const shader = gl.createShader(type);
      gl.shaderSource(shader, source);
      gl.compileShader(shader);
      gl.attachShader(program, shader);
      gl.deleteShader(shader);
    }
    gl.linkProgram(program);
    if (!gl.getProgramParameter(program,gl.LINK_STATUS)) throw Error(gl.getProgramInfoLog(program));
    gl.useProgram(program);
    const uniform = name => gl.getUniformLocation(program, name);
    const grid = uniform('grid'), mesh = uniform('mesh');
    const hill = uniform('hill'), spread = uniform('spread'), current = uniform('current');
    gl.enable(gl.DEPTH_TEST);
    gl.enable(gl.BLEND);
    gl.blendFunc(gl.ONE, gl.ONE_MINUS_SRC_ALPHA);
    let cols, rows;
    return {
      setup(w,h,scale,palette) {
        cols = Math.round(w*1.14*.31);
        rows = Math.round(h*.36);
        gl.viewport(0,0,canvas.width,canvas.height);
        gl.uniform2f(uniform('viewport'),canvas.width,canvas.height);
        gl.uniform1f(uniform('scale'),scale);
        gl.uniform3fv(uniform('palette'),palette.flatMap(hex =>
          hex.slice(1).match(/../g).map(pair => parseInt(pair,16)/255)));
      },
      draw(seconds) {
        const time = seconds * .25;
        reshape(time);
        gl.uniform4fv(hill,peaks);
        gl.uniform2fv(spread,widths);
        gl.uniform2f(current,Math.sin(.31*time),Math.sin(.239*time + 1.2));
        gl.depthMask(true);
        gl.clear(gl.COLOR_BUFFER_BIT | gl.DEPTH_BUFFER_BIT);
        gl.colorMask(false,false,false,false);
        gl.uniform1i(mesh,1);
        gl.uniform2f(grid,160,90);
        gl.drawArrays(gl.TRIANGLES,0,160*90*6);
        gl.depthMask(false);
        gl.colorMask(true,true,true,true);
        gl.uniform1i(mesh,0);
        gl.uniform2f(grid,cols,rows);
        gl.drawArrays(gl.POINTS,0,cols*rows*3);
      }
    };
  }

  // Static equivalent for browsers without GPU rendering.
  function still(w,h,scale,palette) {
    const ctx = canvas.getContext('2d');
    ctx.setTransform(scale,0,0,scale,0,0);
    ctx.clearRect(0,0,w,h);
    let seed = 47;
    const random = () => (seed = seed * 16807 % 2147483647) / 2147483647;
    reshape(0);
    const horizon = new Float32Array(w).fill(h);
    for (let z=1; z>0; z-=2/h) {
      for (let x=0; x<w; x++) {
        let height = 0;
        for (let i=0; i<hills.length; i++) {
          const dz = z - peaks[4*i+1];
          const u = (x/w - peaks[4*i] - peaks[4*i+2]*dz) / widths[2*i];
          const v = dz / widths[2*i+1];
          height += peaks[4*i+3]*Math.exp(-.5*(u*u+v*v));
        }
        const y = h*(.61+.41*z-.92*height);
        if (y>horizon[x]) continue;
        const step = Math.min(8,horizon[x]-y);
        horizon[x] = y;
        const size = .51 + random()*.82;
        ctx.fillStyle = palette[Math.min(6,Math.floor(height*10.3+random()*1.4+.25))];
        ctx.globalAlpha = (.36+random()*.58)*Math.min(1,(1-z)*5,z*8);
        ctx.fillRect(x+random(), y+random()*step,size,size);
      }
    }
  }

  let scene, visible = false, request, previous, elapsed = 0;
  function tick(now) {
    if (now-previous >= 1000/30 - 1) {
      elapsed += Math.min(50,now-previous)/1000;
      previous = now;
      scene.draw(elapsed);
    }
    request = requestAnimationFrame(tick);
  }

  function update() {
    cancelAnimationFrame(request);
    if (root.dataset.design !== 'density' || !visible || document.hidden) return;
    const width = frame.clientWidth, height = frame.clientHeight;
    if (width < 4 || height < 4 || getComputedStyle(frame).position !== 'absolute') return;

    // Bound both the point count and the pixel buffer, even on very large displays.
    const fit = Math.min(1, 2048/width, 1200/height, Math.sqrt(1000000/(width*height)));
    const w = Math.floor(width*fit), h = Math.floor(height*fit);
    const scale = Math.min(2, (window.devicePixelRatio || 1)/fit);
    const pixelWidth = Math.round(w*scale), pixelHeight = Math.round(h*scale);
    if (scene === undefined) {
      try {
        const gl = canvas.getContext('webgl2',{
          antialias:false, powerPreference:'low-power', failIfMajorPerformanceCaveat:true
        });
        scene = gl && renderer(gl);
      } catch (error) {
        console.warn(error);
        const replacement = document.createElement('canvas');
        canvas.replaceWith(replacement);
        canvas = replacement;
        scene = null;
      }
    }
    const palette = colors[root.dataset.theme] || colors.light;
    if (canvas.width !== pixelWidth) canvas.width = pixelWidth;
    if (canvas.height !== pixelHeight) canvas.height = pixelHeight;
    if (!scene) return still(w,h,scale,palette);
    scene.setup(w,h,scale,palette);
    scene.draw(elapsed);
    if (!motion.matches) {
      previous = performance.now();
      request = requestAnimationFrame(tick);
    }
  }

  canvas.addEventListener('webglcontextlost', event => {
    event.preventDefault();
    cancelAnimationFrame(request);
  });
  canvas.addEventListener('webglcontextrestored', () => { scene = undefined; update(); });
  new IntersectionObserver(([entry]) => { visible = entry.isIntersecting; update(); }).observe(frame);
  new ResizeObserver(update).observe(frame);
  new MutationObserver(update).observe(root,{attributeFilter:['data-theme','data-design']});
  document.addEventListener('visibilitychange',update);
  motion.addEventListener('change',update);
})();
