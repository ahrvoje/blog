(() => {
  const { PI, sin, cos, hypot, atan2, acos } = Math;

  // Return positions in units of one step. The colour uses the previous turn.
  function walk(count, heading) {
    const points = [{ x: 0, y: 0 }];
    let x = 0, y = 0;
    for (let n = 1; n <= count; n++) {
      const angle = heading(n);
      x += cos(angle);
      y += sin(angle);
      const turn = heading(n - 2) - heading(n - 1);
      const green = 1 / (1 + 1e14 * sin(turn) ** 16);
      points.push({ x, y, green: Math.round(255 * green) });
    }
    return points;
  }

  function fixed(count, h, a, d) {
    return walk(count, n => ((h - n * a - d * (n * (n + 1) / 2)) % 360) * PI / 180);
  }

  // Rotate the chord from the notch to the tip until it points down.
  function upright(points, tip) {
    const { x, y } = points[tip];
    const length = hypot(x, y);
    return points.map(p => ({
      x: (x*p.y - y*p.x) / length,
      y: -(x*p.x + y*p.y) / length,
      green: p.green
    }));
  }

  function reflect(half) {
    const points = half.slice();
    for (let i = half.length - 2; i >= 0; i--) {
      points.push({ x: -half[i].x, y: half[i].y, green: half[i+1].green });
    }
    return points;
  }

  function heart(B, H) {
    const d = 360 / (H + B);
    const a = 180 - (0.5 - 10*B) * d;
    const steps = 10*H;
    const path = upright(fixed(2*steps, 0, a, d), steps);
    line('continued', path);
    draw('mirror', reflect(path.slice(0, steps+1)), 3.9, 9);

    // One unit segment per predicted passage between coils.
    const half = walk(10, k => PI * B * (k-1) * (k-20));
    return reflect(upright(half, 10));
  }

  function steer(targets, m) {
    const M = m*m, L = 2*(targets.length-1), N = L*M;
    const links = targets.slice(1).map((p, j) => ({
      x: p.x - targets[j].x, y: p.y - targets[j].y
    }));
    const b = 0.54 * Math.max(...links.map(p => hypot(p.x, p.y)));
    const initial = links.flatMap(({ x, y }) => {
      const beta = atan2(y, x), alpha = acos(hypot(x, y) / (2*b));
      return [beta - alpha, beta + alpha];
    });

    // Each translate of the Fejér kernel is a shift by M samples.
    const weights = Float64Array.from({ length: N }, (_, n) => {
      const x = PI * (n / M - 0.5);
      return (sin(x) / (L * sin(x / L))) ** 2;
    });
    const angles = initial.slice();
    const phase = new Float64Array(N);
    for (let pass = 0; pass < 30; pass++) {
      for (let n = 0; n < N; n++) {
        let sum = 0;
        for (let j = 0; j < L; j++) sum += angles[j] * weights[(n - j*M + N) % N];
        phase[n] = sum;
      }
      const points = walk(N, n => {
        const r = n % M;
        return phase[(n + N) % N] - PI * ((r*M + r*r) % (2*M)) / M;
      });

      // Solve for two angle corrections using the original pair of tangents.
      let error = 0;
      for (let j = 0; j < L; j += 2) {
        const p = points[j*M], q = points[(j+2)*M];
        const dx = (q.x - p.x) / m - links[j/2].x / b;
        const dy = (q.y - p.y) / m - links[j/2].y / b;
        error = Math.max(error, hypot(dx, dy));
        const u = initial[j], v = initial[j+1], det = sin(v - u);
        angles[j] -= (dx * cos(v) + dy * sin(v)) / det;
        angles[j+1] += (dx * cos(u) + dy * sin(u)) / det;
      }
      if (error < 1e-11) return { points, targets, initial, b, M };
    }
    throw new Error('Heart did not converge');
  }

  function line(id, vertices) {
    document.getElementById(id).setAttribute('points',
      vertices.map(({ x, y }) => x.toFixed(5) + ',' + (-y).toFixed(5)).join(' '));
  }

  function tree(id, increment) {
    const turn = 1;
    const points = fixed(122300, 5, turn, increment);
    const centres = [];
    for (let angle = 180; ; angle += 360) {
      const n = Math.round((angle - turn) / increment);
      if (n >= points.length) break;
      const p = points[n-1], q = points[n];
      centres.push({ x: (p.x + q.x) / 2, y: (p.y + q.y) / 2 });
    }
    line(id, centres);
    return points;
  }

  function construction({ points, targets, initial, b, M }) {
    line('polygon', targets);

    // Divide by the first complex chord to map its endpoints to 0 and 1.
    const dx = targets[1].x - targets[0].x, dy = targets[1].y - targets[0].y;
    const scale = 1 / (dx*dx + dy*dy);
    function local(x, y) {
      return { x: (x*dx + y*dy)*scale, y: (y*dx - x*dy)*scale };
    }
    line('triangle', [local(0, 0), local(b*cos(initial[0]), b*sin(initial[0])), local(dx, dy)]);
    const step = b / Math.sqrt(M);
    line('detail', points.slice(0, 2*M+1).map(p => local(step*p.x, step*p.y)));
  }

  function draw(id, points, pen, seconds) {
    const svg = document.getElementById(id);
    const controls = svg.nextElementSibling;
    const button = controls.querySelector('button');
    const slider = controls.querySelector('input');
    const count = points.length - 1;
    slider.max = count;
    let left = 0, right = 0, top = 0, bottom = 0;
    for (const { x, y } of points) {
      left = Math.min(left, x);
      right = Math.max(right, x);
      top = Math.min(top, -y);
      bottom = Math.max(bottom, -y);
    }
    const pad = Math.max(right - left, bottom - top) * 0.045;
    svg.setAttribute('viewBox', [left-pad, top-pad, right-left+2*pad, bottom-top+2*pad].join(' '));
    svg.setAttribute('stroke-width', pen);
    const xy = points.map(p => p.x.toFixed(3) + ',' + (-p.y).toFixed(3));

    // Keep completed runs of one colour intact while the last run grows.
    let step = 0, frame;
    function show(n) {
      if (n < step) {
        svg.replaceChildren();
        step = 0;
      }
      while (step < n) {
        const green = points[step+1].green;
        if (!step || points[step].green !== green) {
          const path = document.createElementNS(svg.namespaceURI, 'path');
          path.setAttribute('stroke', 'color-mix(in srgb, var(--on) ' + green*100/255 + '%, var(--accent))');
          path.setAttribute('d', 'M' + xy[step]);
          svg.append(path);
        }
        const start = step + 1;
        do step++; while (step < n && points[step+1].green === green);
        const path = svg.lastChild;
        path.setAttribute('d', path.getAttribute('d') + ' ' + xy.slice(start, step+1).join(' '));
      }
      slider.value = n;
      controls.querySelector('output').value = n.toLocaleString('fr-FR') + ' / ' + count.toLocaleString('fr-FR');
      button.textContent = n === count ? 'Replay' : frame ? 'Pause' : 'Play';
    }
    function stop() {
      cancelAnimationFrame(frame);
      frame = 0;
      show(step);
    }
    function play() {
      const start = performance.now(), from = step === count ? 0 : step;
      function tick(now) {
        const n = Math.min(count, from + Math.floor(Math.max(0, now-start) * count / (1000*seconds)));
        frame = n < count ? requestAnimationFrame(tick) : 0;
        show(n);
      }
      tick(start);
    }
    button.onclick = () => frame ? stop() : play();
    slider.oninput = () => {
      const n = +slider.value;
      stop();
      show(n);
    };
    show(count);
  }

  const increment = 0.105956622;
  draw('tree', tree('centres', increment), 5, 15);
  tree('shifted', increment + 1e-8);
  const design = steer(heart(1/80, 1521), 39);
  construction(design);
  draw('heart', design.points, 3.9, 12);
  draw('stroke', fixed(121, 0, 180 - 180/121, 360/121), 0.045, 7);
  draw('star', fixed(30005, 68, 72, 720/6001), 4, 8);
})();
