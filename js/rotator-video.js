/* ============================================================
   ЕКСПОРТ ІСТОРІЇ У ВІДЕО (спільний для 1D і 2D ротаторів)

   Модель програє збережені кадри історії, малює кожен на своїй
   канві, а цей модуль забирає з неї зображення, додає білий фон і
   підпис часу та кодує відео просто в браузері.

   Основний шлях: WebCodecs (VideoEncoder, H.264) + пакування у MP4
   бібліотекою mp4-muxer (vendor/mp4-muxer, ліцензія MIT). Кодування
   йде швидше за реальний час, а кожен кадр має точну позначку часу.
   Запасний шлях для браузерів без WebCodecs: MediaRecorder, запис
   у реальному часі у WebM.

   Використання:
     RotatorVideo.export({
       canvas,              // канва, на якій модель малює кадр
       frames,              // кількість кадрів
       fps,                 // кадрів за секунду
       draw(i),             // намалювати кадр i; повертає підпис (рядок)
       baseName,            // початок назви файлу
       onProgress(p),       // p від 0 до 1
       isCancelled(),       // true — зупинити
     }) -> Promise<{ ok, format, cancelled }>
   ============================================================ */
(function () {
  'use strict';

  const MUXER_URL = '../vendor/mp4-muxer/mp4-muxer.js';
  const MAX_SIDE = 1920;            // більші кадри зменшуються
  let muxerPromise = null;

  function loadMuxer() {
    if (window.Mp4Muxer) return Promise.resolve(window.Mp4Muxer);
    if (!muxerPromise) {
      muxerPromise = new Promise((resolve, reject) => {
        const s = document.createElement('script');
        s.src = MUXER_URL;
        s.onload = () => window.Mp4Muxer ? resolve(window.Mp4Muxer) : reject(new Error('mp4-muxer не завантажився'));
        s.onerror = () => reject(new Error('mp4-muxer не завантажився'));
        document.head.appendChild(s);
      }).catch(e => { muxerPromise = null; throw e; });
    }
    return muxerPromise;
  }

  // Межі намальованого вмісту (alpha > 0) на прозорій канві.
  function contentBox(canvas, pad) {
    const w = canvas.width, h = canvas.height;
    let data;
    try { data = canvas.getContext('2d').getImageData(0, 0, w, h).data; }
    catch (e) { return { x: 0, y: 0, w, h }; }
    let minX = w, minY = h, maxX = -1, maxY = -1;
    for (let y = 0; y < h; y++) {
      const row = y * w * 4;
      for (let x = 0; x < w; x++) {
        if (data[row + x * 4 + 3] !== 0) {
          if (x < minX) minX = x;
          if (x > maxX) maxX = x;
          if (y < minY) minY = y;
          if (y > maxY) maxY = y;
        }
      }
    }
    if (maxX < 0) return { x: 0, y: 0, w, h };
    const x0 = Math.max(0, minX - pad), y0 = Math.max(0, minY - pad);
    const x1 = Math.min(w - 1, maxX + pad), y1 = Math.min(h - 1, maxY + pad);
    return { x: x0, y: y0, w: x1 - x0 + 1, h: y1 - y0 + 1 };
  }

  function unionBox(a, b) {
    const x0 = Math.min(a.x, b.x), y0 = Math.min(a.y, b.y);
    const x1 = Math.max(a.x + a.w, b.x + b.w), y1 = Math.max(a.y + a.h, b.y + b.h);
    return { x: x0, y: y0, w: x1 - x0, h: y1 - y0 };
  }

  const even = v => Math.max(2, Math.round(v / 2) * 2);
  const nextTask = () => new Promise(r => setTimeout(r, 0));
  const sleep = ms => new Promise(r => setTimeout(r, ms));

  function stamp() {
    const d = new Date(), p = n => String(n).padStart(2, '0');
    return `${d.getFullYear()}${p(d.getMonth() + 1)}${p(d.getDate())}_${p(d.getHours())}${p(d.getMinutes())}${p(d.getSeconds())}`;
  }

  function download(blob, name) {
    const url = URL.createObjectURL(blob);
    const a = document.createElement('a');
    a.href = url; a.download = name;
    document.body.appendChild(a); a.click(); a.remove();
    setTimeout(() => URL.revokeObjectURL(url), 4000);
  }

  // Кадр на вихідній канві: білий фон, вирізана область, підпис часу.
  function compose(out, ctx, src, box, footer, label) {
    ctx.fillStyle = '#ffffff';
    ctx.fillRect(0, 0, out.width, out.height);
    ctx.imageSmoothingQuality = 'high';
    // Вміст вписується в кадр зі збереженням пропорцій і центрується:
    // вузька смуга (ланцюжок 1D) отримує білі поля згори і знизу.
    const availW = out.width, availH = out.height - footer;
    const k = Math.min(availW / box.w, availH / box.h);
    const dw = box.w * k, dh = box.h * k;
    ctx.drawImage(src, box.x, box.y, box.w, box.h, (availW - dw) / 2, (availH - dh) / 2, dw, dh);
    if (label) {
      const fs = Math.round(footer * 0.5);
      ctx.fillStyle = '#1d1d1f';
      ctx.font = `500 ${fs}px "JetBrains Mono", "SF Mono", Menlo, Consolas, monospace`;
      ctx.textBaseline = 'middle';
      ctx.textAlign = 'left';
      ctx.fillText(label, Math.round(footer * 0.45), out.height - footer / 2);
    }
  }

  async function pickAvcConfig(width, height, fps, bitrate) {
    if (typeof VideoEncoder === 'undefined' || typeof VideoFrame === 'undefined') return null;
    for (const codec of ['avc1.640028', 'avc1.4d0028', 'avc1.42e028', 'avc1.42001f']) {
      const cfg = { codec, width, height, bitrate, framerate: fps, latencyMode: 'quality', avc: { format: 'avc' } };
      try {
        const r = await VideoEncoder.isConfigSupported(cfg);
        if (r && r.supported) return cfg;
      } catch (e) { /* наступний профіль */ }
    }
    return null;
  }

  async function encodeMp4(o, out, ctx, box, footer, cfg) {
    const Mp4Muxer = await loadMuxer();
    const target = new Mp4Muxer.ArrayBufferTarget();
    const muxer = new Mp4Muxer.Muxer({
      target,
      video: { codec: 'avc', width: out.width, height: out.height, frameRate: o.fps },
      fastStart: 'in-memory',
    });
    let failure = null;
    const encoder = new VideoEncoder({
      output: (chunk, meta) => muxer.addVideoChunk(chunk, meta),
      error: e => { failure = e; },
    });
    encoder.configure(cfg);
    const dur = Math.round(1e6 / o.fps);
    for (let i = 0; i < o.frames; i++) {
      if (failure) throw failure;
      if (o.isCancelled && o.isCancelled()) { try { encoder.close(); } catch (e) {} return { cancelled: true }; }
      const label = o.draw(i);
      compose(out, ctx, o.canvas, box, footer, label);
      const frame = new VideoFrame(out, { timestamp: i * dur, duration: dur });
      encoder.encode(frame, { keyFrame: i % (2 * o.fps) === 0 });
      frame.close();
      if (o.onProgress) o.onProgress((i + 1) / o.frames);
      // не даємо черзі кодувальника рости й лишаємо сторінку чуйною
      if (encoder.encodeQueueSize > 4 || i % 4 === 3) await nextTask();
      while (encoder.encodeQueueSize > 8) await sleep(4);
    }
    await encoder.flush();
    if (failure) throw failure;
    encoder.close();
    muxer.finalize();
    return { blob: new Blob([target.buffer], { type: 'video/mp4' }), ext: 'mp4' };
  }

  async function recordWebm(o, out, ctx, box, footer, bitrate) {
    if (typeof MediaRecorder === 'undefined' || !out.captureStream) throw new Error('Браузер не вміє записувати відео');
    const types = ['video/mp4;codecs=avc1', 'video/webm;codecs=vp9', 'video/webm;codecs=vp8', 'video/webm'];
    const mime = types.find(t => MediaRecorder.isTypeSupported(t));
    if (!mime) throw new Error('Браузер не вміє записувати відео');
    const stream = out.captureStream(0);
    const track = stream.getVideoTracks()[0];
    const rec = new MediaRecorder(stream, { mimeType: mime, videoBitsPerSecond: bitrate });
    const parts = [];
    rec.ondataavailable = e => { if (e.data && e.data.size) parts.push(e.data); };
    const stopped = new Promise(r => { rec.onstop = r; });
    rec.start();
    let cancelled = false;
    const period = 1000 / o.fps;
    let next = performance.now();
    for (let i = 0; i < o.frames; i++) {
      if (o.isCancelled && o.isCancelled()) { cancelled = true; break; }
      compose(out, ctx, o.canvas, box, footer, o.draw(i));
      if (track.requestFrame) track.requestFrame();
      if (o.onProgress) o.onProgress((i + 1) / o.frames);
      next += period;
      await sleep(Math.max(0, next - performance.now()));
    }
    rec.stop();
    await stopped;
    track.stop();
    if (cancelled) return { cancelled: true };
    const ext = mime.startsWith('video/mp4') ? 'mp4' : 'webm';
    return { blob: new Blob(parts, { type: mime.split(';')[0] }), ext };
  }

  async function exportVideo(o) {
    if (!o.frames || o.frames < 2) throw new Error('В історії замало кадрів для відео');
    const dpr = window.devicePixelRatio || 1;
    const pad = Math.round(10 * dpr);

    // Область кадру: об'єднання вмісту першого, середнього й останнього
    // кадрів, щоб обрізання не «дихало» протягом відео.
    let box = null;
    for (const i of [0, o.frames >> 1, o.frames - 1]) {
      o.draw(i);
      const b = contentBox(o.canvas, pad);
      box = box ? unionBox(box, b) : b;
    }
    const scale = Math.min(1, MAX_SIDE / Math.max(box.w, box.h));
    const width = even(box.w * scale);
    const footer = even(Math.max(28, Math.min(64, width * 0.045)));
    // Кадр не вужчий за 3:1, інакше програвачі показують тонку смужку.
    const height = even(Math.max(box.h * scale, width / 3)) + footer;

    const out = document.createElement('canvas');
    out.width = width; out.height = height;
    const ctx = out.getContext('2d');

    // Тонкі кольорові лінії погано стискаються, тому бітрейт із запасом.
    // Файл збирається в пам'яті, тому для довгих роликів бітрейт
    // обмежується так, щоб файл не перевищував приблизно 250 МБ.
    const seconds = o.frames / o.fps;
    const bitrate = Math.round(Math.min(16e6, 250e6 * 8 / seconds, Math.max(2.5e6, width * height * o.fps * 0.22)));

    let res = null;
    const cfg = await pickAvcConfig(width, height, o.fps, bitrate);
    if (cfg) {
      try { res = await encodeMp4(o, out, ctx, box, footer, cfg); }
      catch (e) { console.warn('MP4 через WebCodecs не вдався, пробую запис у реальному часі:', e); res = null; }
    }
    if (!res) res = await recordWebm(o, out, ctx, box, footer, bitrate);
    if (res.cancelled) return { ok: false, cancelled: true };
    download(res.blob, `${o.baseName}_${stamp()}.${res.ext}`);
    return { ok: true, format: res.ext, bytes: res.blob.size, width, height, frames: o.frames, fps: o.fps };
  }

  /* «Уся історія стисло»: тривалість росте разом з історією, але не
     довша за хвилину. Кожен збережений кадр показується один раз при
     30 кадрах/с, доки їх не більше 1800 (60 с); якщо більше — беремо
     1800 рівномірно. Якщо кадрів мало, знижуємо частоту, щоб ролик
     тривав хоча б близько 12 секунд. */
  const FIT_MAX_FRAMES = 1800;
  function plan(available) {
    const frames = Math.min(available, FIT_MAX_FRAMES);
    const fps = Math.max(8, Math.min(30, Math.round(frames / 12)));
    const pick = new Array(frames);
    for (let i = 0; i < frames; i++) {
      pick[i] = frames === 1 ? 0 : Math.round(i * (available - 1) / (frames - 1));
    }
    return { frames, fps, pick };
  }

  /* Відео з заданою швидкістю. rate — скільки модельного часу минає за
     секунду на екрані при швидкості 1×; speed — множник (1 — як на
     екрані при 1×, 8 — увосьмеро швидше). Для кожного кадру відео
     (30 кадрів/с) береться найближчий за часом збережений кадр історії;
     якщо кадрів історії менше, ніж треба, сусідні кадри відео
     повторюються. times — зростаючі модельні часи збережених кадрів. */
  const VIDEO_FPS = 30;
  function framesAtSpeed(times, rate, speed) {
    const span = times[times.length - 1] - times[0];
    return Math.floor(span / (rate * speed / VIDEO_FPS)) + 1;
  }
  function planBySpeed(times, rate, speed) {
    const frames = framesAtSpeed(times, rate, speed);
    const step = rate * speed / VIDEO_FPS, t0 = times[0];
    const pick = new Array(frames);
    let j = 0;
    for (let i = 0; i < frames; i++) {
      const t = t0 + i * step;
      while (j + 1 < times.length && Math.abs(times[j + 1] - t) <= Math.abs(times[j] - t)) j++;
      pick[i] = j;
    }
    return { frames, fps: VIDEO_FPS, pick };
  }

  function fmtDuration(sec) {
    sec = Math.max(1, Math.round(sec));
    if (sec < 60) return sec + ' с';
    const m = Math.floor(sec / 60), r = sec % 60;
    return m + ' хв' + (r ? ' ' + r + ' с' : '');
  }

  /* Меню вибору швидкості під кнопкою. Повертає Promise з числом
     (множник швидкості), рядком 'fit' (уся історія за ~20 с) або null,
     якщо меню закрили. Найдовший дозволений ролик — 10 хвилин. */
  const SPEEDS = [0.5, 1, 2, 4, 8, 16];
  const MAX_SECONDS = 600;
  let openMenu = null;

  function ensureMenuStyle() {
    if (document.getElementById('rv-menu-style')) return;
    const st = document.createElement('style');
    st.id = 'rv-menu-style';
    st.textContent = `
.rv-menu{position:absolute;z-index:1000;min-width:230px;padding:6px;background:#fff;border:1px solid var(--line-2,#d2d2d7);border-radius:8px;box-shadow:0 8px 28px rgba(0,0,0,.14);font-family:var(--font-numeric,ui-monospace,Menlo,monospace);font-size:12px;color:var(--text,#1d1d1f)}
.rv-menu .rv-title{padding:6px 10px 8px;font-size:10px;letter-spacing:.1em;text-transform:uppercase;color:var(--text-mute,#6e6e73)}
.rv-menu button{display:flex;justify-content:space-between;gap:18px;width:100%;padding:7px 10px;border:0;border-radius:5px;background:transparent;font:inherit;color:inherit;cursor:pointer;text-align:left}
.rv-menu button:hover:not(:disabled),.rv-menu button:focus-visible{background:rgba(0,113,227,.09);color:var(--accent,#0071e3);outline:none}
.rv-menu button:disabled{color:var(--text-dim,#a1a1a6);cursor:default}
.rv-menu button.rv-default{font-weight:600}
.rv-menu .rv-dur{color:var(--text-mute,#6e6e73);font-weight:400}
.rv-menu hr{border:0;border-top:1px solid var(--line-2,#e5e5ea);margin:5px 4px}
.rv-toast{position:absolute;z-index:1001;padding:8px 12px;background:#fff;border:1px solid #d70015;border-radius:8px;box-shadow:0 8px 24px rgba(215,0,21,.16);font-family:var(--font-numeric,ui-monospace,Menlo,monospace);font-size:12px;color:#d70015;white-space:nowrap;pointer-events:none;opacity:0;transform:translateY(-4px);transition:opacity .15s ease,transform .15s ease}
.rv-toast.rv-show{opacity:1;transform:none}`;
    document.head.appendChild(st);
  }

  function chooseSpeed(anchor, info) {
    if (openMenu) openMenu(null);
    ensureMenuStyle();
    return new Promise(resolve => {
      const menu = document.createElement('div');
      menu.className = 'rv-menu';
      menu.setAttribute('role', 'menu');
      const title = document.createElement('div');
      title.className = 'rv-title';
      title.textContent = 'Швидкість відео';
      menu.appendChild(title);

      const close = value => {
        if (openMenu !== close) return;
        openMenu = null;
        menu.remove();
        document.removeEventListener('pointerdown', outside, true);
        document.removeEventListener('keydown', onKey, true);
        window.removeEventListener('resize', onResize);
        resolve(value);
      };
      const outside = e => { if (!menu.contains(e.target)) close(null); };
      const onKey = e => { if (e.key === 'Escape') { e.preventDefault(); close(null); } };
      const onResize = () => close(null);

      const addRow = (label, seconds, value, isDefault) => {
        const b = document.createElement('button');
        b.type = 'button';
        b.setAttribute('role', 'menuitem');
        if (isDefault) b.className = 'rv-default';
        const l = document.createElement('span'); l.textContent = label;
        const d = document.createElement('span'); d.className = 'rv-dur';
        const tooLong = seconds > MAX_SECONDS, tooShort = seconds < 1;
        d.textContent = tooLong ? 'понад 10 хв' : tooShort ? 'закоротко' : fmtDuration(seconds);
        b.disabled = tooLong || tooShort;
        b.append(l, d);
        b.addEventListener('click', () => close(value));
        menu.appendChild(b);
        return b;
      };

      let focus = null;
      for (const sp of SPEEDS) {
        const sec = framesAtSpeed(info.times, info.rate, sp) / VIDEO_FPS;
        const label = String(sp).replace('.', ',') + '×';
        const b = addRow(label, sec, sp, sp === 1);
        if (!b.disabled && (focus === null || sp === 1)) focus = focus && sp !== 1 ? focus : b;
      }
      menu.appendChild(document.createElement('hr'));
      const fit = plan(info.times.length);
      const fitRow = addRow('уся історія стисло', fit.frames / fit.fps, 'fit', false);
      if (!focus) focus = fitRow;

      document.body.appendChild(menu);
      const r = anchor.getBoundingClientRect();
      const mw = menu.offsetWidth;
      const left = Math.max(8, Math.min(window.innerWidth - mw - 8, r.right - mw));
      menu.style.left = (left + window.scrollX) + 'px';
      menu.style.top = (r.bottom + 6 + window.scrollY) + 'px';

      openMenu = close;
      // слухачі ставимо після поточного кліку, щоб він не закрив меню
      setTimeout(() => {
        if (openMenu !== close) return;
        document.addEventListener('pointerdown', outside, true);
        document.addEventListener('keydown', onKey, true);
        window.addEventListener('resize', onResize);
        if (focus && !focus.disabled) focus.focus({ preventScroll: true });
      }, 0);
    });
  }

  /* Коротке червоне повідомлення під кнопкою; саме зникає. Напис на
     кнопці при цьому не змінюється. */
  let toastEl = null, toastTimer = 0;
  function toast(anchor, text, ms) {
    ensureMenuStyle();
    if (toastEl) { toastEl.remove(); toastEl = null; }
    clearTimeout(toastTimer);
    const el = document.createElement('div');
    el.className = 'rv-toast';
    el.setAttribute('role', 'status');
    el.textContent = text;
    document.body.appendChild(el);
    const r = anchor.getBoundingClientRect();
    const left = Math.max(8, Math.min(window.innerWidth - el.offsetWidth - 8, r.right - el.offsetWidth));
    el.style.left = (left + window.scrollX) + 'px';
    el.style.top = (r.bottom + 6 + window.scrollY) + 'px';
    toastEl = el;
    requestAnimationFrame(() => el.classList.add('rv-show'));
    toastTimer = setTimeout(() => {
      el.classList.remove('rv-show');
      setTimeout(() => { el.remove(); if (toastEl === el) toastEl = null; }, 200);
    }, ms || 1500);
  }

  window.RotatorVideo = { export: exportVideo, plan, planBySpeed, chooseSpeed, toast };
})();
