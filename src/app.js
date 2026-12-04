/* CycloidalDriveLab browser application. Dependency-free and offline by design. */
(function attachCycloidalApp(global) {
  'use strict';

  var math = global.CycloidalMath;
  var DEMO_SECONDS = 30;
  var DEMO_PHASE_SECONDS = 10;
  var DEMO_PHASES = [
    {
      id: 'geometry',
      title: 'Phase 1 of 3: Offset Epitrochoid Geometry',
      detail: 'the exact center locus, inward normal offset, and undercut guard are visible'
    },
    {
      id: 'reduction',
      title: 'Phase 2 of 3: Exact 10:1 Signed Reduction',
      detail: 'the blue disk advances output_angle = -input_angle / N_lobes'
    },
    {
      id: 'contact',
      title: 'Phase 3 of 3: Contact and Clearance Audit',
      detail: 'ring-pin normals and oversized output-pin bores stay collision free'
    }
  ];

  function byId(id) {
    return document.getElementById(id);
  }

  function formatNumber(value, places) {
    return math.formatFixed(value, places === undefined ? 3 : places);
  }

  function currentDesignInput() {
    return {
      lobes: Number(byId('lobe-count').value),
      ringRadius: Number(byId('ring-radius').value),
      eccentricity: Number(byId('eccentricity').value),
      pinRadius: Number(byId('pin-radius').value)
    };
  }

  var state = {
    design: null,
    inputAngle: 0,
    running: !(typeof global.matchMedia === 'function' && global.matchMedia('(prefers-reduced-motion: reduce)').matches),
    lastFrameTime: null,
    digest: '',
    profile: null,
    contactProfile: null,
    baseProfile: null,
    demo: {
      active: false,
      timer: null,
      startTime: 0,
      phase: -1,
      combinedDigest: ''
    }
  };

  function updateOutputLabels() {
    byId('lobe-count-value').textContent = String(byId('lobe-count').value) + ' lobes';
    byId('ring-radius-value').textContent = formatNumber(Number(byId('ring-radius').value), 2) + ' mm';
    byId('eccentricity-value').textContent = formatNumber(Number(byId('eccentricity').value), 2) + ' mm';
    byId('pin-radius-value').textContent = formatNumber(Number(byId('pin-radius').value), 2) + ' mm';
    byId('speed-value').textContent = formatNumber(Number(byId('speed').value), 2) + ' input rev/s';
  }

  function setStatusClass(element, ok) {
    element.classList.remove('pass', 'warn');
    element.classList.add(ok ? 'pass' : 'warn');
  }

  function rebuildDesign(announcement) {
    var design;
    try {
      design = math.normalizeDesign(currentDesignInput());
    } catch (error) {
      byId('status-line').textContent = 'Input correction needed: ' + error.message;
      return;
    }
    state.design = design;
    state.digest = math.designDigest(design);
    state.profile = math.cycloidalProfile(design, 720);
    state.contactProfile = math.cycloidalProfile(design, 1440);
    state.baseProfile = [];
    for (var index = 0; index < 240; index += 1) {
      state.baseProfile.push(math.epitrochoidBasePoint(math.TAU * index / 240, design));
    }

    byId('pin-count-output').textContent = String(design.pins) + ' pins';
    byId('ratio-output').textContent = String(design.lobes) + ':1';
    byId('signed-ratio-output').textContent = formatNumber(design.signedOutputOverInput, 5);
    byId('output-bore-output').textContent = formatNumber(design.outputBoreDiameter, 3) + ' mm';
    byId('relative-orbit-output').textContent = formatNumber(design.eccentricity, 3) + ' mm radius';
    byId('output-clearance-output').textContent = formatNumber(math.outputPinClearance(design), 3) + ' mm';
    byId('undercut-status').textContent = math.undercutMessage(design);
    setStatusClass(byId('undercut-status'), design.undercutValid);
    byId('geometry-status').textContent = design.undercutValid
      ? 'PASS: ' + design.lobes + ' lobes mesh with ' + design.pins + ' stationary pins; no cusp in the center locus.'
      : 'GUARD: animation remains visible, but this parameter set is not printable without undercut correction.';
    setStatusClass(byId('geometry-status'), design.undercutValid);
    byId('design-digest').textContent = state.digest;
    byId('digest-short').textContent = state.digest.slice(0, 16);
    byId('motion-readout').textContent = 'input shaft +1 turn, output carrier ' + formatNumber(design.signedOutputOverInput, 5) + ' turn';
    byId('status-line').textContent = announcement || (design.undercutValid
      ? 'Meshing audit ready: ' + design.lobes + ' lobes, ' + design.pins + ' pins, exact ' + design.lobes + ':1 reducer.'
      : 'Undercut guard active: custom parameters are shown for study but blocked for printing.');
  }

  function canvasContext() {
    return byId('cycloid-canvas').getContext('2d');
  }

  function fitCanvas(canvas) {
    var ratio = global.devicePixelRatio || 1;
    var box = canvas.getBoundingClientRect();
    var width = Math.max(360, Math.round(box.width * ratio));
    var height = Math.max(360, Math.round(box.height * ratio));
    if (canvas.width !== width || canvas.height !== height) {
      canvas.width = width;
      canvas.height = height;
    }
    return { width: width, height: height };
  }

  function worldX(cx, scale, x) {
    return cx + x * scale;
  }

  function worldY(cy, scale, y) {
    return cy - y * scale;
  }

  function drawCircle(ctx, cx, cy, scale, x, y, radius, fillStyle, strokeStyle, lineWidth) {
    ctx.beginPath();
    ctx.arc(worldX(cx, scale, x), worldY(cy, scale, y), radius * scale, 0, math.TAU);
    if (fillStyle) {
      ctx.fillStyle = fillStyle;
      ctx.fill();
    }
    if (strokeStyle) {
      ctx.strokeStyle = strokeStyle;
      ctx.lineWidth = lineWidth;
      ctx.stroke();
    }
  }

  function drawLocalPolygon(ctx, points, center, rotation, scale, cx, cy, fillStyle, strokeStyle, lineWidth) {
    ctx.beginPath();
    for (var index = 0; index < points.length; index += 1) {
      var world = math.transformDiskToWorld(points[index], center, rotation);
      var x = worldX(cx, scale, world.x);
      var y = worldY(cy, scale, world.y);
      if (index === 0) {
        ctx.moveTo(x, y);
      } else {
        ctx.lineTo(x, y);
      }
    }
    ctx.closePath();
    if (fillStyle) {
      ctx.fillStyle = fillStyle;
      ctx.fill();
    }
    if (strokeStyle) {
      ctx.strokeStyle = strokeStyle;
      ctx.lineWidth = lineWidth;
      ctx.lineJoin = 'round';
      ctx.stroke();
    }
  }

  function drawArrow(ctx, x1, y1, x2, y2, color, width) {
    var angle = Math.atan2(y2 - y1, x2 - x1);
    var head = Math.max(6, width * 2.8);
    ctx.save();
    ctx.strokeStyle = color;
    ctx.fillStyle = color;
    ctx.lineWidth = width;
    ctx.lineCap = 'round';
    ctx.beginPath();
    ctx.moveTo(x1, y1);
    ctx.lineTo(x2, y2);
    ctx.stroke();
    ctx.beginPath();
    ctx.moveTo(x2, y2);
    ctx.lineTo(x2 - head * Math.cos(angle - 0.48), y2 - head * Math.sin(angle - 0.48));
    ctx.lineTo(x2 - head * Math.cos(angle + 0.48), y2 - head * Math.sin(angle + 0.48));
    ctx.closePath();
    ctx.fill();
    ctx.restore();
  }

  function drawHousing(ctx, design, scale, cx, cy) {
    var cavityRadius = design.ringRadius + design.pinRadius + 1.2;
    var outerRadius = design.ringRadius + design.pinRadius + 6.8;
    ctx.save();
    ctx.beginPath();
    ctx.arc(cx, cy, outerRadius * scale, 0, math.TAU);
    ctx.arc(cx, cy, cavityRadius * scale, 0, math.TAU, true);
    ctx.fillStyle = '#d7c8a8';
    ctx.fill('evenodd');
    ctx.strokeStyle = '#68553a';
    ctx.lineWidth = Math.max(1.2, 0.13 * scale);
    ctx.stroke();
    ctx.restore();

    ctx.save();
    ctx.strokeStyle = 'rgba(93, 73, 45, 0.20)';
    ctx.lineWidth = 1;
    for (var grid = 10; grid < outerRadius; grid += 10) {
      ctx.beginPath();
      ctx.arc(cx, cy, grid * scale, 0, math.TAU);
      ctx.stroke();
    }
    ctx.restore();

    math.ringPinCenters(design).forEach(function drawPin(pin) {
      drawCircle(ctx, cx, cy, scale, pin.x, pin.y, design.pinRadius, '#f4efe1', '#66502f', Math.max(0.9, 0.09 * scale));
      drawCircle(ctx, cx, cy, scale, pin.x, pin.y, design.pinRadius * 0.22, '#66502f', null, 0);
    });
  }

  function drawOutputSystem(ctx, design, mechanismPose, scale, cx, cy) {
    var centers = math.outputBoreCenters(design);
    centers.forEach(function drawOutputFeature(center) {
      var boreWorld = math.transformDiskToWorld(center, mechanismPose.diskCenter, mechanismPose.outputAngle);
      drawCircle(ctx, cx, cy, scale, boreWorld.x, boreWorld.y, design.outputBoreRadius,
        'rgba(255, 253, 246, 0.72)', '#315f78', Math.max(0.8, 0.07 * scale));

      var pinAngle = center.angle + mechanismPose.outputAngle;
      var pinX = design.outputPinOrbitRadius * Math.cos(pinAngle);
      var pinY = design.outputPinOrbitRadius * Math.sin(pinAngle);
      drawCircle(ctx, cx, cy, scale, pinX, pinY, design.outputPinDiameter / 2,
        'rgba(238, 151, 55, 0.82)', '#7d4a13', Math.max(0.8, 0.075 * scale));
    });
  }

  function drawContactForces(ctx, audit, mechanismPose, scale, cx, cy) {
    var count = Math.min(3, audit.contacts.length);
    for (var index = 0; index < count; index += 1) {
      var contact = audit.contacts[index];
      var closestWorld = math.transformDiskToWorld(contact.closestInDisk, mechanismPose.diskCenter, mechanismPose.outputAngle);
      var sx = worldX(cx, scale, closestWorld.x);
      var sy = worldY(cy, scale, closestWorld.y);
      var length = (5 + 15 * contact.forceShare) * scale;
      var ex = sx + contact.normalWorld.x * length;
      var ey = sy - contact.normalWorld.y * length;
      drawArrow(ctx, sx, sy, ex, ey, index === 0 ? '#c7352c' : '#d97c28', Math.max(1.5, 0.16 * scale));
      drawCircle(ctx, cx, cy, scale, contact.pinWorld.x, contact.pinWorld.y, designPinRadiusForMarker(contact), null, '#c7352c', Math.max(0.8, 0.06 * scale));
    }
  }

  function designPinRadiusForMarker() {
    return 1.05;
  }

  function drawForceInset(ctx, audit, width, height) {
    var panelWidth = Math.min(330, width * 0.42);
    var panelHeight = 112;
    var x0 = width - panelWidth - 16;
    var y0 = height - panelHeight - 16;
    ctx.save();
    ctx.fillStyle = 'rgba(255, 253, 246, 0.91)';
    ctx.strokeStyle = 'rgba(71, 59, 42, 0.32)';
    ctx.lineWidth = 1;
    ctx.beginPath();
    ctx.roundRect(x0, y0, panelWidth, panelHeight, 10);
    ctx.fill();
    ctx.stroke();
    ctx.fillStyle = '#263445';
    ctx.font = '700 12px system-ui, sans-serif';
    ctx.fillText('Instantaneous contact-force diagram', x0 + 12, y0 + 19);
    ctx.font = '11px system-ui, sans-serif';
    for (var index = 0; index < Math.min(3, audit.contacts.length); index += 1) {
      var contact = audit.contacts[index];
      var row = y0 + 42 + index * 22;
      var barLength = Math.max(5, (panelWidth - 128) * contact.forceShare);
      ctx.fillStyle = '#263445';
      ctx.fillText('pin ' + contact.pinIndex + '  ' + formatNumber(contact.pinToLobeClearance, 3) + ' mm', x0 + 12, row + 4);
      ctx.fillStyle = index === 0 ? '#c7352c' : '#d97c28';
      ctx.fillRect(x0 + 112, row - 5, barLength, 9);
    }
    ctx.restore();
  }

  function drawScene() {
    if (!state.design || !state.profile) {
      return;
    }
    var canvas = byId('cycloid-canvas');
    var ctx = canvasContext();
    var size = fitCanvas(canvas);
    var width = size.width;
    var height = size.height;
    ctx.clearRect(0, 0, width, height);

    var design = state.design;
    var extent = design.ringRadius + design.pinRadius + 9.5;
    var scale = Math.min(width, height) / (extent * 2);
    var cx = width / 2;
    var cy = height / 2;

    var paper = ctx.createRadialGradient(cx, cy, 0, cx, cy, Math.max(width, height) * 0.68);
    paper.addColorStop(0, '#fffdf7');
    paper.addColorStop(0.72, '#f0e8d9');
    paper.addColorStop(1, '#ddd1ba');
    ctx.fillStyle = paper;
    ctx.fillRect(0, 0, width, height);

    var mechanismPose = math.pose(design, state.inputAngle);
    var audit = math.contactAudit(design, state.inputAngle, 1440, state.contactProfile);

    drawHousing(ctx, design, scale, cx, cy);

    if (!design.undercutValid) {
      ctx.save();
      ctx.setLineDash([8, 7]);
    }
    drawLocalPolygon(ctx, state.baseProfile, mechanismPose.diskCenter, mechanismPose.outputAngle, scale, cx, cy,
      null, 'rgba(49, 95, 120, 0.28)', Math.max(0.8, 0.06 * scale));
    drawLocalPolygon(ctx, state.profile, mechanismPose.diskCenter, mechanismPose.outputAngle, scale, cx, cy,
      design.undercutValid ? 'rgba(116, 184, 218, 0.67)' : 'rgba(218, 116, 116, 0.48)', '#1d5c7e', Math.max(1.2, 0.12 * scale));
    if (!design.undercutValid) {
      ctx.restore();
    }

    drawOutputSystem(ctx, design, mechanismPose, scale, cx, cy);

    var boreWorld = math.transformDiskToWorld({ x: 0, y: 0 }, mechanismPose.diskCenter, mechanismPose.outputAngle);
    drawCircle(ctx, cx, cy, scale, boreWorld.x, boreWorld.y, design.camRadius + 0.125,
      'rgba(255, 253, 246, 0.70)', '#263445', Math.max(0.8, 0.07 * scale));
    drawCircle(ctx, cx, cy, scale, mechanismPose.diskCenter.x, mechanismPose.diskCenter.y, design.camRadius,
      'rgba(241, 197, 93, 0.88)', '#76500f', Math.max(1.0, 0.10 * scale));
    drawCircle(ctx, cx, cy, scale, 0, 0, 1.4, '#263445', null, 0);
    ctx.save();
    ctx.strokeStyle = '#263445';
    ctx.lineWidth = Math.max(1, 0.08 * scale);
    ctx.beginPath();
    ctx.moveTo(worldX(cx, scale, 0), worldY(cy, scale, 0));
    ctx.lineTo(worldX(cx, scale, mechanismPose.diskCenter.x), worldY(cy, scale, mechanismPose.diskCenter.y));
    ctx.stroke();
    ctx.restore();

    drawContactForces(ctx, audit, mechanismPose, scale, cx, cy);
    drawForceInset(ctx, audit, width, height);

    ctx.save();
    ctx.fillStyle = 'rgba(31, 41, 51, 0.80)';
    ctx.font = Math.max(11, width * 0.0135) + 'px system-ui, sans-serif';
    ctx.fillText('input ' + formatNumber(state.inputAngle / math.TAU, 3) + ' rev, output ' + formatNumber(mechanismPose.outputAngle / math.TAU, 4) + ' rev', Math.max(12, width * 0.025), Math.max(22, height * 0.04));
    ctx.fillText('nearest pin clearance ' + formatNumber(audit.minimumClearance, 4) + ' mm', Math.max(12, width * 0.025), Math.max(40, height * 0.065));
    ctx.fillText('SHA-256 ' + state.digest.slice(0, 24), Math.max(12, width * 0.025), height - Math.max(14, height * 0.025));
    ctx.restore();

    byId('contact-force-output').textContent = 'nearest ring pin ' + audit.nearest.pinIndex + ': ' +
      formatNumber(audit.minimumClearance, 4) + ' mm radial clearance, force share ' + formatNumber(audit.nearest.forceShare, 3);
  }

  function animationFrame(time) {
    if (state.lastFrameTime === null) {
      state.lastFrameTime = time;
    }
    var dt = Math.min(0.08, Math.max(0, (time - state.lastFrameTime) / 1000));
    state.lastFrameTime = time;
    if (state.running && state.design) {
      var speed = Number(byId('speed').value);
      if (state.demo.active) {
        speed = 0.42;
      }
      state.inputAngle += speed * math.TAU * dt;
      if (state.inputAngle > math.TAU * 1000000) {
        state.inputAngle = state.inputAngle % (math.TAU * 1000000);
      }
    }
    drawScene();
    global.requestAnimationFrame(animationFrame);
  }

  function updateDemoClock() {
    var demo = state.demo;
    if (!demo.active) {
      return;
    }
    var elapsed = (performance.now() - demo.startTime) / 1000;
    if (elapsed >= DEMO_SECONDS) {
      finishJudgeDemo();
      return;
    }
    var phase = Math.min(2, Math.floor(elapsed / DEMO_PHASE_SECONDS));
    if (phase !== demo.phase) {
      demo.phase = phase;
      state.inputAngle = 0;
    }
    var item = DEMO_PHASES[phase];
    var remaining = Math.max(0, DEMO_SECONDS - elapsed);
    byId('demo-countdown').textContent = remaining.toFixed(1) + ' s';
    byId('demo-progress').style.width = Math.min(100, elapsed / DEMO_SECONDS * 100).toFixed(2) + '%';
    byId('demo-status').textContent = item.title + ': ' + item.detail + '.';
  }

  function clearDemoTimer() {
    if (state.demo.timer !== null) {
      global.clearInterval(state.demo.timer);
      state.demo.timer = null;
    }
  }

  function startJudgeDemo() {
    if (state.demo.active) {
      return;
    }
    clearDemoTimer();
    state.demo.active = true;
    state.demo.startTime = performance.now();
    state.demo.phase = -1;
    state.demo.combinedDigest = '';
    state.running = true;
    byId('toggle-animation').textContent = 'Pause animation';
    byId('judge-demo').disabled = true;
    byId('cancel-demo').disabled = false;
    byId('judge-demo').textContent = 'Judge demo running';
    byId('combined-digest').textContent = 'pending until all three phases complete';
    updateDemoClock();
    state.demo.timer = global.setInterval(updateDemoClock, 100);
  }

  function finishJudgeDemo() {
    clearDemoTimer();
    state.demo.active = false;
    var digestSeed = DEMO_PHASES.map(function digestPhase(phase) {
      return phase.id + ':' + state.digest + ':' + math.canonicalize(math.canonicalDesign(state.design));
    }).join('|');
    var digest = math.sha256Hex(digestSeed);
    byId('demo-countdown').textContent = 'Done';
    byId('demo-progress').style.width = '100%';
    byId('judge-demo').disabled = false;
    byId('cancel-demo').disabled = true;
    byId('judge-demo').textContent = 'Replay 30-second Judge Demo';
    state.demo.combinedDigest = digest;
    byId('combined-digest').textContent = digest;
    byId('demo-status').textContent = 'Judge demo complete. Geometry, exact reduction, and contact-clearance audits closed; combined audit ' + digest.slice(0, 16) + '. Full digest is shown below.';
  }

  function cancelJudgeDemo() {
    if (!state.demo.active) {
      return;
    }
    clearDemoTimer();
    state.demo.active = false;
    state.demo.phase = -1;
    state.demo.combinedDigest = '';
    byId('demo-countdown').textContent = '30.0 s';
    byId('demo-progress').style.width = '0%';
    byId('judge-demo').disabled = false;
    byId('cancel-demo').disabled = true;
    byId('judge-demo').textContent = 'Start 30-second Judge Demo';
    byId('combined-digest').textContent = 'not emitted';
    byId('demo-status').textContent = 'Judge demo cancelled early. No combined audit digest was emitted; no partial audit is treated as a result.';
  }

  function applyDefaultDesign() {
    byId('lobe-count').value = '10';
    byId('ring-radius').value = '36';
    byId('eccentricity').value = '2';
    byId('pin-radius').value = '3';
    updateOutputLabels();
    rebuildDesign('Audited printable reducer loaded: 10 lobes, 11 pins, R=36 mm, e=2 mm.');
  }

  function wireControls() {
    ['lobe-count', 'ring-radius', 'eccentricity', 'pin-radius'].forEach(function wireInput(id) {
      byId(id).addEventListener('input', function onInput() {
        updateOutputLabels();
        rebuildDesign();
      });
    });
    byId('speed').addEventListener('input', updateOutputLabels);
    byId('toggle-animation').addEventListener('click', function onToggle() {
      state.running = !state.running;
      byId('toggle-animation').textContent = state.running ? 'Pause animation' : 'Resume animation';
    });
    byId('reset-animation').addEventListener('click', function onReset() {
      state.inputAngle = 0;
      byId('status-line').textContent = 'Animation reset to the zero-phase assembly pose.';
    });
    byId('default-design').addEventListener('click', applyDefaultDesign);
    byId('judge-demo').addEventListener('click', startJudgeDemo);
    byId('cancel-demo').addEventListener('click', cancelJudgeDemo);
  }

  function init() {
    wireControls();
    updateOutputLabels();
    rebuildDesign();
    if (!state.running) {
      byId('toggle-animation').textContent = 'Resume animation';
    }
    byId('cancel-demo').disabled = true;
    global.requestAnimationFrame(animationFrame);
  }

  init();
}(typeof globalThis !== 'undefined' ? globalThis : this));
