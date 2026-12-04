/* CycloidalDriveLab mathematical engine. Dependency-free browser/global script. */
(function attachCycloidalMath(global) {
  'use strict';

  var TAU = Math.PI * 2;
  var VERSION = '1.0.0';
  var DEFAULT_N_LOBES = 10;
  var DEFAULT_RING_RADIUS_MM = 36;
  var DEFAULT_ECCENTRICITY_MM = 2;
  var DEFAULT_PIN_RADIUS_MM = 3;
  var PIN_TO_LOBE_CLEARANCE_MM = 0.25;
  var OUTPUT_PIN_COUNT = 5;
  var OUTPUT_PIN_DIAMETER_MM = 6;
  var OUTPUT_PIN_ORBIT_RADIUS_MM = 20;
  var OUTPUT_BORE_EXTRA_DIAMETER_MM = 0.30;
  var CAM_RADIUS_MM = 8;

  function finiteNumber(value, fallback) {
    var number = Number(value);
    return Number.isFinite(number) ? number : fallback;
  }

  function clamp(value, min, max) {
    return Math.min(max, Math.max(min, value));
  }

  function quantize(value, scale) {
    var quantum = scale || 1000000;
    return Math.round((value + 0) * quantum) / quantum;
  }

  function normalizeDesign(input) {
    var source = input || {};
    var lobes = Math.trunc(finiteNumber(source.lobes, DEFAULT_N_LOBES));
    var ringRadius = finiteNumber(source.ringRadius, DEFAULT_RING_RADIUS_MM);
    var eccentricity = finiteNumber(source.eccentricity, DEFAULT_ECCENTRICITY_MM);
    var pinRadius = finiteNumber(source.pinRadius, DEFAULT_PIN_RADIUS_MM);
    if (!Number.isInteger(lobes) || lobes < 5 || lobes > 20) {
      throw new RangeError('lobe count must be an integer from 5 to 20');
    }
    if (!(ringRadius >= 24 && ringRadius <= 60)) {
      throw new RangeError('pin pitch radius R must be from 24 to 60 mm');
    }
    if (!(eccentricity >= 0.4 && eccentricity <= 5)) {
      throw new RangeError('eccentricity e must be from 0.4 to 5 mm');
    }
    if (!(pinRadius >= 1.5 && pinRadius <= 6)) {
      throw new RangeError('pin radius r_p must be from 1.5 to 6 mm');
    }
    var pins = lobes + 1;
    var undercutProduct = eccentricity * pins;
    var outputBoreDiameter = OUTPUT_PIN_DIAMETER_MM + 2 * eccentricity + OUTPUT_BORE_EXTRA_DIAMETER_MM;
    return {
      lobes: lobes,
      pins: pins,
      ringRadius: ringRadius,
      eccentricity: eccentricity,
      pinRadius: pinRadius,
      pinToLobeClearance: PIN_TO_LOBE_CLEARANCE_MM,
      reductionRatio: lobes,
      signedOutputOverInput: -1 / lobes,
      undercutProduct: undercutProduct,
      undercutMargin: ringRadius - undercutProduct,
      undercutValid: undercutProduct < ringRadius,
      outputPinCount: OUTPUT_PIN_COUNT,
      outputPinDiameter: OUTPUT_PIN_DIAMETER_MM,
      outputPinOrbitRadius: OUTPUT_PIN_ORBIT_RADIUS_MM,
      outputBoreDiameter: outputBoreDiameter,
      outputBoreRadius: outputBoreDiameter / 2,
      outputPinRadialClearance: OUTPUT_BORE_EXTRA_DIAMETER_MM / 2,
      camRadius: CAM_RADIUS_MM
    };
  }

  function epitrochoidBasePoint(t, designInput) {
    var d = normalizeDesign(designInput);
    return {
      x: d.ringRadius * Math.cos(t) - d.eccentricity * Math.cos(d.pins * t),
      y: d.ringRadius * Math.sin(t) - d.eccentricity * Math.sin(d.pins * t)
    };
  }

  function epitrochoidDerivative(t, designInput) {
    var d = normalizeDesign(designInput);
    return {
      x: -d.ringRadius * Math.sin(t) + d.eccentricity * d.pins * Math.sin(d.pins * t),
      y: d.ringRadius * Math.cos(t) - d.eccentricity * d.pins * Math.cos(d.pins * t)
    };
  }

  function inwardNormal(t, designInput) {
    var derivative = epitrochoidDerivative(t, designInput);
    var length = Math.hypot(derivative.x, derivative.y);
    if (length <= 1e-12) {
      return { x: 0, y: 0, cusp: true };
    }
    return { x: -derivative.y / length, y: derivative.x / length, cusp: false };
  }

  function cycloidalOffsetPoint(t, designInput) {
    var d = normalizeDesign(designInput);
    var base = epitrochoidBasePoint(t, d);
    var normal = inwardNormal(t, d);
    var offset = d.pinRadius + d.pinToLobeClearance;
    return {
      x: base.x + normal.x * offset,
      y: base.y + normal.y * offset,
      cusp: normal.cusp
    };
  }

  function cycloidalProfile(designInput, samples) {
    var d = normalizeDesign(designInput);
    var count = Math.trunc(samples || 720);
    var points = [];
    for (var index = 0; index < count; index += 1) {
      points.push(cycloidalOffsetPoint(TAU * index / count, d));
    }
    return points;
  }

  function outputAngle(inputAngle, designInput) {
    var d = normalizeDesign(designInput);
    return -inputAngle / d.lobes;
  }

  function diskCenter(inputAngle, designInput) {
    var d = normalizeDesign(designInput);
    return {
      x: d.eccentricity * Math.cos(inputAngle),
      y: d.eccentricity * Math.sin(inputAngle)
    };
  }

  function pose(designInput, inputAngle) {
    var d = normalizeDesign(designInput);
    return {
      inputAngle: inputAngle,
      outputAngle: outputAngle(inputAngle, d),
      diskCenter: diskCenter(inputAngle, d),
      reductionRatio: d.reductionRatio
    };
  }

  function rotate(point, angle) {
    var c = Math.cos(angle);
    var s = Math.sin(angle);
    return {
      x: point.x * c - point.y * s,
      y: point.x * s + point.y * c
    };
  }

  function ringPinCenters(designInput) {
    var d = normalizeDesign(designInput);
    var centers = [];
    for (var index = 0; index < d.pins; index += 1) {
      var angle = TAU * index / d.pins;
      centers.push({ x: d.ringRadius * Math.cos(angle), y: d.ringRadius * Math.sin(angle), angle: angle, index: index });
    }
    return centers;
  }

  function outputBoreCenters(designInput) {
    var d = normalizeDesign(designInput);
    var centers = [];
    for (var index = 0; index < d.outputPinCount; index += 1) {
      var angle = TAU * index / d.outputPinCount;
      centers.push({ x: d.outputPinOrbitRadius * Math.cos(angle), y: d.outputPinOrbitRadius * Math.sin(angle), angle: angle, index: index });
    }
    return centers;
  }

  function transformDiskToWorld(point, center, rotation) {
    var rotated = rotate(point, rotation);
    return { x: rotated.x + center.x, y: rotated.y + center.y };
  }

  function transformWorldToDisk(point, center, rotation) {
    return rotate({ x: point.x - center.x, y: point.y - center.y }, -rotation);
  }

  function pointSegmentDistance(point, a, b) {
    var vx = b.x - a.x;
    var vy = b.y - a.y;
    var length2 = vx * vx + vy * vy;
    var amount = length2 <= 1e-12 ? 0 : ((point.x - a.x) * vx + (point.y - a.y) * vy) / length2;
    amount = clamp(amount, 0, 1);
    var x = a.x + vx * amount;
    var y = a.y + vy * amount;
    return { distance: Math.hypot(point.x - x, point.y - y), x: x, y: y, amount: amount };
  }

  function closestOnProfile(point, profile) {
    var best = null;
    for (var index = 0; index < profile.length; index += 1) {
      var a = profile[index];
      var b = profile[(index + 1) % profile.length];
      var candidate = pointSegmentDistance(point, a, b);
      candidate.segmentIndex = index;
      if (!best || candidate.distance < best.distance) {
        best = candidate;
      }
    }
    return best;
  }

  function contactAudit(designInput, inputAngle, samples, profileOverride) {
    var d = normalizeDesign(designInput);
    var profile = profileOverride || cycloidalProfile(d, samples || 720);
    var mechanismPose = pose(d, inputAngle);
    var contacts = [];
    ringPinCenters(d).forEach(function inspectPin(pin) {
      var inDisk = transformWorldToDisk(pin, mechanismPose.diskCenter, mechanismPose.outputAngle);
      var closest = closestOnProfile(inDisk, profile);
      var centerClearance = closest.distance - d.pinRadius;
      var contactNormalDisk = {
        x: inDisk.x - closest.x,
        y: inDisk.y - closest.y
      };
      var length = Math.hypot(contactNormalDisk.x, contactNormalDisk.y);
      if (length > 1e-12) {
        contactNormalDisk.x /= length;
        contactNormalDisk.y /= length;
      }
      var contactNormalWorld = rotate(contactNormalDisk, mechanismPose.outputAngle);
      contacts.push({
        pinIndex: pin.index,
        pinWorld: { x: pin.x, y: pin.y },
        pinInDisk: inDisk,
        closestInDisk: { x: closest.x, y: closest.y },
        centerToBoundaryDistance: closest.distance,
        pinToLobeClearance: centerClearance,
        normalWorld: contactNormalWorld,
        forceShare: Math.max(0, 1 - Math.max(0, centerClearance - d.pinToLobeClearance) / 0.35)
      });
    });
    contacts.sort(function byClearance(a, b) {
      return a.pinToLobeClearance - b.pinToLobeClearance;
    });
    return {
      pose: mechanismPose,
      profile: profile,
      contacts: contacts,
      nearest: contacts[0],
      minimumClearance: contacts[0].pinToLobeClearance
    };
  }

  function outputPinRelativeCenter(inputAngle, designInput) {
    var d = normalizeDesign(designInput);
    var angle = inputAngle * (1 + 1 / d.lobes);
    return {
      x: -d.eccentricity * Math.cos(angle),
      y: -d.eccentricity * Math.sin(angle),
      radius: d.eccentricity,
      angle: angle
    };
  }

  function outputPinClearance(designInput) {
    var d = normalizeDesign(designInput);
    return d.outputBoreRadius - d.eccentricity - d.outputPinDiameter / 2;
  }

  function undercutMessage(designInput) {
    var d = normalizeDesign(designInput);
    var productText = formatFixed(d.undercutProduct, 3);
    var radiusText = formatFixed(d.ringRadius, 3);
    if (d.undercutValid) {
      return 'PASS: e x N_pins = ' + productText + ' mm < R = ' + radiusText + ' mm; margin ' + formatFixed(d.undercutMargin, 3) + ' mm';
    }
    return 'GUARD: e x N_pins = ' + productText + ' mm is not below R = ' + radiusText + ' mm; reduce e or raise R before printing';
  }

  function utf8Bytes(text) {
    var bytes = [];
    for (var i = 0; i < text.length; i += 1) {
      var code = text.charCodeAt(i);
      if (code >= 0xd800 && code <= 0xdbff && i + 1 < text.length) {
        var low = text.charCodeAt(i + 1);
        if (low >= 0xdc00 && low <= 0xdfff) {
          code = 0x10000 + ((code - 0xd800) << 10) + (low - 0xdc00);
          i += 1;
        }
      }
      if (code < 0x80) {
        bytes.push(code);
      } else if (code < 0x800) {
        bytes.push(0xc0 | (code >> 6));
        bytes.push(0x80 | (code & 0x3f));
      } else if (code < 0x10000) {
        bytes.push(0xe0 | (code >> 12));
        bytes.push(0x80 | ((code >> 6) & 0x3f));
        bytes.push(0x80 | (code & 0x3f));
      } else {
        bytes.push(0xf0 | (code >> 18));
        bytes.push(0x80 | ((code >> 12) & 0x3f));
        bytes.push(0x80 | ((code >> 6) & 0x3f));
        bytes.push(0x80 | (code & 0x3f));
      }
    }
    return bytes;
  }

  var SHA256_K = [
    0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1, 0x923f82a4, 0xab1c5ed5,
    0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3, 0x72be5d74, 0x80deb1fe, 0x9bdc06a7, 0xc19bf174,
    0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc, 0x2de92c6f, 0x4a7484aa, 0x5cb0a9dc, 0x76f988da,
    0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7, 0xc6e00bf3, 0xd5a79147, 0x06ca6351, 0x14292967,
    0x27b70a85, 0x2e1b2138, 0x4d2c6dfc, 0x53380d13, 0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85,
    0xa2bfe8a1, 0xa81a664b, 0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070,
    0x19a4c116, 0x1e376c08, 0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f, 0x682e6ff3,
    0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208, 0x90befffa, 0xa4506ceb, 0xbef9a3f7, 0xc67178f2
  ];

  function rotateRight(value, bits) {
    return (value >>> bits) | (value << (32 - bits));
  }

  function hexWord(value) {
    return ('00000000' + (value >>> 0).toString(16)).slice(-8);
  }

  function sha256BytesHex(byteSource) {
    var bytes = Array.prototype.slice.call(byteSource);
    var bitLengthHigh = Math.floor(bytes.length / 0x20000000);
    var bitLengthLow = (bytes.length << 3) >>> 0;
    bytes.push(0x80);
    while (bytes.length % 64 !== 56) {
      bytes.push(0);
    }
    bytes.push((bitLengthHigh >>> 24) & 255, (bitLengthHigh >>> 16) & 255, (bitLengthHigh >>> 8) & 255, bitLengthHigh & 255);
    bytes.push((bitLengthLow >>> 24) & 255, (bitLengthLow >>> 16) & 255, (bitLengthLow >>> 8) & 255, bitLengthLow & 255);

    var hash = [0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a, 0x510e527f, 0x9b05688c, 0x1f83d9ab, 0x5be0cd19];
    var words = new Array(64);
    for (var block = 0; block < bytes.length; block += 64) {
      for (var t = 0; t < 16; t += 1) {
        var wordIndex = block + t * 4;
        words[t] = ((bytes[wordIndex] << 24) | (bytes[wordIndex + 1] << 16) | (bytes[wordIndex + 2] << 8) | bytes[wordIndex + 3]) | 0;
      }
      for (var expand = 16; expand < 64; expand += 1) {
        var w15 = words[expand - 15];
        var w2 = words[expand - 2];
        var s0 = rotateRight(w15, 7) ^ rotateRight(w15, 18) ^ (w15 >>> 3);
        var s1 = rotateRight(w2, 17) ^ rotateRight(w2, 19) ^ (w2 >>> 10);
        words[expand] = (words[expand - 16] + s0 + words[expand - 7] + s1) | 0;
      }
      var a = hash[0];
      var b = hash[1];
      var c = hash[2];
      var d = hash[3];
      var e = hash[4];
      var f = hash[5];
      var g = hash[6];
      var hh = hash[7];
      for (var round = 0; round < 64; round += 1) {
        var bigS1 = rotateRight(e, 6) ^ rotateRight(e, 11) ^ rotateRight(e, 25);
        var choice = (e & f) ^ ((~e) & g);
        var temp1 = (hh + bigS1 + choice + SHA256_K[round] + words[round]) | 0;
        var bigS0 = rotateRight(a, 2) ^ rotateRight(a, 13) ^ rotateRight(a, 22);
        var majority = (a & b) ^ (a & c) ^ (b & c);
        var temp2 = (bigS0 + majority) | 0;
        hh = g;
        g = f;
        f = e;
        e = (d + temp1) | 0;
        d = c;
        c = b;
        b = a;
        a = (temp1 + temp2) | 0;
      }
      hash[0] = (hash[0] + a) | 0;
      hash[1] = (hash[1] + b) | 0;
      hash[2] = (hash[2] + c) | 0;
      hash[3] = (hash[3] + d) | 0;
      hash[4] = (hash[4] + e) | 0;
      hash[5] = (hash[5] + f) | 0;
      hash[6] = (hash[6] + g) | 0;
      hash[7] = (hash[7] + hh) | 0;
    }
    return hash.map(hexWord).join('');
  }

  function sha256Hex(text) {
    return sha256BytesHex(utf8Bytes(String(text)));
  }

  function canonicalize(value) {
    if (value === null || typeof value === 'number' || typeof value === 'string' || typeof value === 'boolean') {
      if (typeof value === 'number' && !Number.isFinite(value)) {
        throw new TypeError('cannot canonicalize a non-finite number');
      }
      return JSON.stringify(value);
    }
    if (Array.isArray(value)) {
      return '[' + value.map(canonicalize).join(',') + ']';
    }
    if (value && typeof value === 'object') {
      return '{' + Object.keys(value).sort().map(function mapKey(key) {
        return JSON.stringify(key) + ':' + canonicalize(value[key]);
      }).join(',') + '}';
    }
    throw new TypeError('unsupported canonical value');
  }

  function canonicalDesign(designInput) {
    var d = normalizeDesign(designInput);
    return {
      eccentricityMm: quantize(d.eccentricity),
      epitrochoidX: 'x(t)=R cos(t)-e cos(N_pins t)',
      epitrochoidY: 'y(t)=R sin(t)-e sin(N_pins t)',
      exactReductionRatio: d.lobes + ':1',
      inwardNormalOffsetMm: quantize(d.pinRadius + d.pinToLobeClearance),
      lobes: d.lobes,
      outputAngleEquation: 'output_angle=-input_angle/N_lobes',
      outputBoreDiameterMm: quantize(d.outputBoreDiameter),
      pinPitchRadiusMm: quantize(d.ringRadius),
      pinRadiusMm: quantize(d.pinRadius),
      pins: d.pins,
      signedOutputOverInput: quantize(d.signedOutputOverInput),
      undercutMarginMm: quantize(d.undercutMargin),
      undercutValid: d.undercutValid,
      units: 'mm',
      version: VERSION
    };
  }

  function designDigest(designInput) {
    return sha256Hex(canonicalize(canonicalDesign(designInput)));
  }

  function formatFixed(value, places) {
    var text = Number(value).toFixed(places === undefined ? 3 : places);
    text = text.replace(/(\.\d*?)0+$/, '$1').replace(/\.$/, '');
    return text === '-0' ? '0' : text;
  }

  global.CycloidalMath = {
    TAU: TAU,
    VERSION: VERSION,
    DEFAULT_N_LOBES: DEFAULT_N_LOBES,
    PIN_TO_LOBE_CLEARANCE_MM: PIN_TO_LOBE_CLEARANCE_MM,
    OUTPUT_BORE_EXTRA_DIAMETER_MM: OUTPUT_BORE_EXTRA_DIAMETER_MM,
    normalizeDesign: normalizeDesign,
    epitrochoidBasePoint: epitrochoidBasePoint,
    epitrochoidDerivative: epitrochoidDerivative,
    inwardNormal: inwardNormal,
    cycloidalOffsetPoint: cycloidalOffsetPoint,
    cycloidalProfile: cycloidalProfile,
    outputAngle: outputAngle,
    diskCenter: diskCenter,
    pose: pose,
    rotate: rotate,
    ringPinCenters: ringPinCenters,
    outputBoreCenters: outputBoreCenters,
    transformDiskToWorld: transformDiskToWorld,
    transformWorldToDisk: transformWorldToDisk,
    closestOnProfile: closestOnProfile,
    contactAudit: contactAudit,
    outputPinRelativeCenter: outputPinRelativeCenter,
    outputPinClearance: outputPinClearance,
    undercutMessage: undercutMessage,
    utf8Bytes: utf8Bytes,
    sha256BytesHex: sha256BytesHex,
    sha256Hex: sha256Hex,
    canonicalize: canonicalize,
    canonicalDesign: canonicalDesign,
    designDigest: designDigest,
    formatFixed: formatFixed
  };
}(typeof globalThis !== 'undefined' ? globalThis : this));
