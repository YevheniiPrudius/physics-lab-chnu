'use strict';

/* ============================================================
   Модель 1.6 · Модель Поттса 3D на відеокарті (WebGL2).
   Куб L×L×L зберігається як атлас зрізів z у текстурі RGBA8:
   канал R — стан вузла (0 — нерухома частинка, 1…Q — орієнтація
   зерна або фаза). Монте-Карло йде шаховими підґратками: вузли
   однієї підґратки не є сусідами, тож їх можна оновлювати одночасно.
   ============================================================ */

/* ============================================================
   ВИПАДНІ СПИСКИ — дані
   ============================================================ */
const SCENARIOS = [
  { value: 'normal', label: 'Нормальний ріст зерен',
    description: 'Кожна комірка стартує з випадковою орієнтацією. Межі рухаються до своїх центрів кривини, малі зерна зникають, і середній розмір росте як t^(1/2). Усі межі мають однакову енергію і рухливість.',
    p: { mode: 'grain', Z: 26, Q: 200, T: 1.0, L: 96 } },
  { value: 'abnormal', label: 'Аномальний ріст · рухливі межі',
    description: 'Три орієнтації з двохсот — особливі (темні): їхні межі рухаються вільно, а межі між звичайними зернами — у 20 разів повільніше. Перші 20 MCS усі межі рухаються однаково — формується дрібнозерниста структура; далі особливі зерна переростають її і поглинають.',
    p: { mode: 'abnormal', Z: 26, Q: 200, T: 1.0, L: 96, mu: 0.05 } },
  { value: 'pinned', label: 'Частинки · закріплення Зінера',
    description: 'У зразку розкидано нерухомі частинки другої фази (або пори) — кубики 3×3×3 комірки, 10 % об\'єму. Межа, що проходить через частинку, коротша, тому відірватися від неї невигідно. Ріст сповільнюється і зупиняється на граничному розмірі зерна.',
    p: { mode: 'pinned', Z: 26, Q: 200, T: 1.0, L: 96, fp: 10 } },
  { value: 'two50', label: 'Двофазна структура · 50:50',
    description: 'Два стани, кількість кожного зберігається: сусідні комірки лише міняються місцями. З перемішаного стану виникає взаємопроникна структура двох фаз, яка укрупнюється дифузією, ℓ ~ t^(1/3).',
    p: { mode: 'two', Z: 6, T: 1.35, L: 64, c: 50, speedIdx: 4 } },
  { value: 'two20', label: 'Двофазна структура · краплі меншості',
    description: 'Склад 20:80. Фаза меншості збирається в окремі краплі; великі ростуть за рахунок малих — дозрівання Оствальда. У прозорому вигляді видно самі краплі.',
    p: { mode: 'two', Z: 6, T: 1.35, L: 64, c: 20, speedIdx: 4 } },
  { value: 'custom', label: 'Власні параметри',
    description: 'Параметри, змінені вручну. Оберіть тип досліду, сусідів і значення повзунків.' }
];

const MODE_OPTIONS = [
  { value: 'grain', label: 'Ріст зерен',
    description: 'Комірка пробує перейняти орієнтацію випадкового сусіда. Енергія — кількість пар сусідів із різними орієнтаціями, тож система скорочує площу меж зерен.' },
  { value: 'abnormal', label: 'Аномальний ріст',
    description: 'Той самий ріст зерен, але межі між звичайними зернами мають знижену рухливість μ. Межі трьох особливих орієнтацій рухаються з рухливістю 1.' },
  { value: 'pinned', label: 'Ріст зерен із частинками',
    description: 'Частина комірок — нерухомі частинки другої фази або пори. Вони не змінюються і вважаються «чужими» для будь-якого зерна, тому закріплюють межі.' },
  { value: 'two', label: 'Двофазна структура',
    description: 'Два стани зі збереженням складу: стан змінюється лише обміном двох сусідніх комірок (динаміка Кавасакі). Модель розшарування бінарного сплаву.' }
];

const NEIGH_OPTIONS = [
  { value: '26', label: '26 сусідів',
    description: 'Усі комірки, що торкаються даної гранню, ребром або вершиною. Енергія межі слабко залежить від її напрямку, межі гладкі, закріплення на ґратці мале. Стандартний вибір для росту зерен у 3D.' },
  { value: '6', label: '6 сусідів',
    description: 'Лише комірки зі спільною гранню — проста кубічна ґратка. Рахується найшвидше, але межі охоче лягають уздовж граней куба. Двофазна структура завжди рахується з 6 сусідами.' }
];

const PARAM_INFO = {
  L: {
    title: 'L · розмір куба',
    desc: 'Кількість комірок уздовж ребра куба з періодичними межами. Число комірок росте як L³: куб 128³ — це понад два мільйони комірок.',
    formula: 'N = L^3',
    notes: ['Зміна L починає дослід заново', 'Більший L — довший автомодельний етап росту, але повільніший розрахунок']
  },
  Q: {
    title: 'Q · кількість орієнтацій',
    desc: 'Число можливих орієнтацій зерна. Що більше Q, то рідше два сусідні зерна випадково мають однакову орієнтацію і зливаються.',
    formula: '\\sigma_i \\in \\{1, 2, \\ldots, Q\\}',
    notes: ['Q = 2 — два стани без збереження їхніх часток (як у моделі Ізінга після гартування)', 'Для аномального росту Q не менше 4', 'Для двофазної структури станів завжди два', 'Q — число орієнтацій, а не число зерен']
  },
  T: {
    title: 'T · температура, J/k_B',
    desc: 'Температура в правилі Метрополіса, в одиницях енергії однієї пари сусідів J. Помірна температура робить межі шорсткими і знімає закріплення на ґратці; надто висока — руйнує самі зерна. Для двофазної структури поруч показано T/T_c.',
    formula: 'P = \\min\\left(1,\\; e^{-\\Delta E / T}\\right)',
    notes: ['Ріст зерен із 26 сусідами: T близько 1', 'Двофазна структура: T_c ≈ 2.26; розшарування можливе лише нижче T_c і не для всякого складу']
  },
  mu: {
    title: 'μ · рухливість звичайних меж',
    desc: 'Імовірність прийняти крок на межі між двома звичайними зернами множиться на μ. Межі особливих зерен мають рухливість 1. Що менше μ, то сильніша перевага особливих зерен.',
    formula: 'P = \\mu \\cdot \\min\\left(1,\\; e^{-\\Delta E / T}\\right)',
    notes: ['μ = 1 — звичайний ріст зерен', 'Перші 20 MCS — підготовчий відпал із μ = 1 для всіх меж', 'Особливих орієнтацій три; при Q < 12 — менше (не більше чверті від Q), тому Q не менше 4', 'У малому кубі особливих зерен лише кілька, і вони можуть зникнути ще під час підготовчого відпалу — тоді повторіть дослід або візьміть більший L', 'Діє лише для типу «Аномальний ріст»']
  },
  fp: {
    title: 'f · об\'ємна частка частинок',
    desc: 'Частка об\'єму, зайнята нерухомими частинками — кубиками 3×3×3 комірки, розкиданими випадково. Більше частинок — менший граничний розмір зерна.',
    notes: ['Діє лише для типу «Ріст зерен із частинками»', 'f = 0 — звичайний ріст зерен']
  },
  c: {
    title: 'c · склад',
    desc: 'Частка комірок фази A (синя). Зберігається протягом усього досліду. При c = 50 % фази взаємопроникні, при малому c фаза A утворює окремі краплі.',
    notes: ['Діє лише для типу «Двофазна структура»']
  },
  speed: {
    title: 'Швидкість часу',
    desc: 'Темп показу: 1× відповідає одному MCS за кадр. На фізику не впливає. Якщо відеокарта чи процесор не встигає, за кадр рахується менше кроків, а час на графіках лишається правильним.',
    notes: ['Можна змінювати під час досліду']
  },
  cut: {
    title: 'Виріз кута',
    desc: 'Прибирає з куба кут заданого розміру, щоб було видно структуру всередині. На розрахунок не впливає.',
    notes: ['0 — цілий куб']
  },
  st_t: {
    title: 't · час',
    desc: 'Час у кроках Монте-Карло (MCS). Для росту зерен один MCS — одна спроба на кожну комірку; для двофазної структури — одна спроба обміну на кожну пару сусідів.',
    notes: ['Шкала MCS не має прямого відповідника у фізичному часі']
  },
  st_ell: {
    title: 'ℓ · середня хорда',
    desc: 'Середня довжина відрізка всередині одного зерна уздовж прямих, паралельних ребрам куба. Хорди рахуються прямо, уздовж усіх трьох осей. Комірки частинок пропускаються: якщо по обидва боки частинки те саме зерно, хорда триває. Для двофазної структури беруться хорди фази A після фільтра теплового шуму.',
    formula: '\\ell = \\frac{1}{N_{\\text{хорд}}} \\sum_k l_k',
    notes: ['Ріст зерен без частинок: практично збігається з 1/B', 'Для рівновісних зерен середній діаметр приблизно в півтора раза більший за ℓ', 'Очікувані закони на великих часах: ℓ ~ t^(1/2) для нормального росту зерен, ℓ ~ t^(1/3) для двофазної структури']
  },
  st_B: {
    title: 'B · густина меж',
    desc: 'Частка пар найближчих сусідів (через грань) із різними станами. Пропорційна площі меж в одиниці об\'єму. Пари з частинкою не рахуються; для двофазної структури — після фільтра теплового шуму.',
    formula: 'B = \\frac{N_{\\text{різних}}}{N_{\\text{пар}}}',
    notes: ['Випадкове поле: B ≈ 1 − 1/Q', 'Одне зерно: B = 0']
  },
  st_x: {
    title: 'Четверта величина',
    desc: 'Залежить від типу досліду: частка об\'єму особливих зерен (аномальний ріст), частка частинок (ріст із частинками) або частка фази A (двофазна структура — має лишатися сталою).',
    notes: []
  },
  kin_data: {
    title: 'ℓ(t) у подвійних логарифмічних координатах',
    desc: 'Точки (log t, log ℓ). Степеневий закон ℓ ~ t^n у таких координатах — пряма з нахилом n. Кольорові точки входять у фіт, сірі — ні.',
    formula: '\\log \\ell = n \\log t + \\log A',
    notes: ['Сірі точки на початку — перехідний етап', 'Сірі точки наприкінці — зерна сумірні з кубом (ℓ > L/4)']
  },
  kin_fit: {
    title: 'Фіт степеневого закону',
    desc: 'Пряма методом найменших квадратів через точки після перших 10 MCS і до ℓ = L/4. Похибка n — формальна похибка фіту одного прогону; сусідні точки не є незалежними. У тому самому вікні рахується й закон із початковим розміром: ℓ² = C + K·t для зерен, ℓ³ = C + K·t для двох фаз.',
    formula: '\\ell(t) = A\\, t^{n}',
    notes: ['Нормальний ріст зерен: очікується n = 1/2', 'Двофазна структура: очікується n = 1/3, на доступних часах зазвичай менше', 'Для аномального росту і росту з частинками очікуваного n немає']
  },
  chord_now: {
    title: 'Розподіл хорд у показаний момент',
    desc: 'Розподіл довжин хорд уздовж трьох осей куба, поділених на їхнє середнє ℓ (для двофазної структури — хорд фази A). Якщо форма розподілу не змінюється з часом, хоча самі зерна ростуть, це ознака динамічного скейлінгу.',
    notes: ['«понад 4» — частка хорд, довших за 4ℓ: вони лежать правіше краю графіка']
  },
  chord_old: {
    title: 'Розподіл хорд раніше',
    desc: 'Той самий розподіл у момент, близький до t/4; справжній час цього запису показано в легенді. Збіг двох кривих у межах розкиду — ознака динамічного скейлінгу, а не його доказ.',
    notes: []
  },
  chord_over: {
    title: 'Хорди поза графіком',
    desc: 'Частка хорд, довших за 4ℓ. Вони входять у нормування розподілу, але лежать правіше краю графіка.',
    notes: []
  }
};

/* ============================================================
   buildCustomDropdown — як у rotators2D
   ============================================================ */
function buildCustomDropdown({ options, value, onChange }) {
  const root = document.createElement('div');
  root.className = 'custom-select';

  const trigger = document.createElement('button');
  trigger.type = 'button';
  trigger.className = 'cs-trigger';
  const currentLabel = document.createElement('span');
  currentLabel.className = 'cs-current';
  const arrow = document.createElement('span');
  arrow.className = 'cs-arrow';
  arrow.textContent = '▾';
  trigger.appendChild(currentLabel);
  trigger.appendChild(arrow);

  const panel = document.createElement('div');
  panel.className = 'cs-panel';
  panel.hidden = true;

  const optList = document.createElement('div');
  optList.className = 'cs-options';

  const tipPane = document.createElement('div');
  tipPane.className = 'cs-tooltip-pane';
  const tipTitle = document.createElement('div');
  tipTitle.className = 'cs-tooltip-title';
  const tipBody = document.createElement('div');
  tipBody.className = 'cs-tooltip-body';
  tipPane.appendChild(tipTitle);
  tipPane.appendChild(tipBody);

  panel.appendChild(optList);
  panel.appendChild(tipPane);

  let currentValue = value;
  let isDisabled = false;
  const items = [];

  function showTip(opt) { tipTitle.textContent = opt.label; tipBody.textContent = opt.description; }
  function setTrigger() {
    const opt = options.find(o => o.value === currentValue);
    if (opt) currentLabel.textContent = opt.label;
  }
  function markActive() {
    items.forEach(el => el.classList.toggle('active', el.dataset.value === currentValue));
  }

  options.forEach(opt => {
    const item = document.createElement('div');
    item.className = 'cs-option';
    item.dataset.value = opt.value;
    item.textContent = opt.label;
    item.addEventListener('mouseenter', () => {
      showTip(opt);
      items.forEach(el => el.classList.remove('hovered'));
      item.classList.add('hovered');
    });
    item.addEventListener('click', () => {
      currentValue = opt.value;
      setTrigger(); markActive(); closePanel();
      if (onChange) onChange(opt.value);
    });
    items.push(item);
    optList.appendChild(item);
  });

  function positionPanel() {
    const rect = trigger.getBoundingClientRect();
    panel.style.top = (rect.bottom + 4) + 'px';
    panel.style.left = rect.left + 'px';
    panel.style.minWidth = rect.width + 'px';
    requestAnimationFrame(() => {
      const pr = panel.getBoundingClientRect();
      if (pr.right > window.innerWidth - 12)
        panel.style.left = Math.max(12, window.innerWidth - pr.width - 12) + 'px';
    });
  }
  function openPanel() {
    if (isDisabled) return;
    document.querySelectorAll('.custom-select.open').forEach(el => {
      if (el !== root) { el.classList.remove('open'); el.querySelector('.cs-panel').hidden = true; }
    });
    panel.hidden = false; root.classList.add('open'); positionPanel();
    const opt = options.find(o => o.value === currentValue);
    if (opt) showTip(opt);
  }
  function closePanel() {
    panel.hidden = true; root.classList.remove('open');
    items.forEach(el => el.classList.remove('hovered'));
  }

  trigger.addEventListener('click', () => panel.hidden ? openPanel() : closePanel());
  document.addEventListener('click', e => { if (!root.contains(e.target) && !panel.contains(e.target)) closePanel(); });
  document.addEventListener('keydown', e => { if (e.key === 'Escape' && !panel.hidden) closePanel(); });
  window.addEventListener('scroll', () => { if (!panel.hidden) positionPanel(); }, {passive:true});
  window.addEventListener('resize', () => { if (!panel.hidden) positionPanel(); });

  root.appendChild(trigger);
  root.appendChild(panel);
  setTrigger(); markActive();

  /* «Посилання на цей дослід» (common.js): програмний вибір значення
     з тими самими наслідками, що й клік користувача. */
  root._labGet = () => String(currentValue);
  root._labSet = v => {
    if (isDisabled) return;
    const opt = options.find(o => String(o.value) === String(v));
    if (!opt || opt.value === currentValue) return;
    currentValue = opt.value; setTrigger(); markActive();
    if (onChange) onChange(opt.value);
  };

  return {
    element: root,
    setValue(v) { currentValue = v; setTrigger(); markActive(); },
    getValue() { return currentValue; },
    setDisabled(flag) {
      isDisabled = !!flag;
      root.classList.toggle('cs-disabled', isDisabled);
      if (isDisabled) closePanel();
    }
  };
}

/* ============================================================
   INFO TOOLTIP для слайдерів
   ============================================================ */
const infoTooltipEl = document.createElement('div');
infoTooltipEl.className = 'info-tooltip';
infoTooltipEl.innerHTML = '<div class="it-title"></div><div class="it-desc"></div><div class="it-formula"></div><ul class="it-notes"></ul>';
document.body.appendChild(infoTooltipEl);
// дозволяємо навести курсор на сам тултип (щоб прокрутити), не втрачаючи його
infoTooltipEl.addEventListener('mouseenter', () => { clearTimeout(infoHideTimer); });
infoTooltipEl.addEventListener('mouseleave', hideInfoTooltip);

let infoShowTimer = null, infoHideTimer = null;

function showInfoTooltip(targetEl) {
  const key = targetEl.dataset.info;
  const info = PARAM_INFO[key];
  if (!info) return;
  clearTimeout(infoHideTimer); clearTimeout(infoShowTimer);
  infoShowTimer = setTimeout(() => {
    infoTooltipEl.querySelector('.it-title').textContent = info.title;
    infoTooltipEl.querySelector('.it-desc').textContent = info.desc;
    // Формула через KaTeX (якщо є)
    const fEl = infoTooltipEl.querySelector('.it-formula');
    if (info.formula && typeof katex !== 'undefined') {
      fEl.style.display = '';
      try { katex.render(info.formula, fEl, {throwOnError:false, displayMode:true}); }
      catch(_) { fEl.textContent = info.formula; }
    } else if (info.formula) {
      fEl.style.display = '';
      fEl.textContent = info.formula;
    } else {
      fEl.style.display = 'none';
      fEl.innerHTML = '';
    }
    const ul = infoTooltipEl.querySelector('.it-notes');
    ul.innerHTML = (info.notes || []).map(n => `<li>${n}</li>`).join('');
    // === позиціонування (стійке до масштабу екрана) ===
    const margin = 12, gap = 8;
    const rect = targetEl.getBoundingClientRect();
    // спершу даємо максимум висоти й міряємо природні розміри
    infoTooltipEl.style.maxHeight = (window.innerHeight - 2 * margin) + 'px';
    infoTooltipEl.style.left = '0px';
    infoTooltipEl.style.top = '0px';
    infoTooltipEl.classList.add('visible');
    let tipR = infoTooltipEl.getBoundingClientRect();

    // обираємо сторону (низ/верх) — де більше місця
    const spaceBelow = window.innerHeight - rect.bottom - gap - margin;
    const spaceAbove = rect.top - gap - margin;
    const placeBelow = (tipR.height <= spaceBelow) || (spaceBelow >= spaceAbove);
    let maxH = Math.max(140, placeBelow ? spaceBelow : spaceAbove);
    infoTooltipEl.style.maxHeight = maxH + 'px';
    tipR = infoTooltipEl.getBoundingClientRect(); // переміряти з урахуванням обмеження

    let top = placeBelow ? (rect.bottom + gap) : (rect.top - gap - tipR.height);
    let left = rect.left + rect.width / 2 - tipR.width / 2;
    // жорстко тримаємо в межах вьюпорта (і верх, і низ видимі)
    left = Math.max(margin, Math.min(left, window.innerWidth - margin - tipR.width));
    top  = Math.max(margin, Math.min(top,  window.innerHeight - margin - tipR.height));
    infoTooltipEl.style.left = left + 'px';
    infoTooltipEl.style.top = top + 'px';
  }, 180);
}
function hideInfoTooltip() {
  clearTimeout(infoShowTimer);
  infoHideTimer = setTimeout(() => infoTooltipEl.classList.remove('visible'), 80);
}

function attachInfoTooltips() {
  const targets = document.querySelectorAll(
    '.slider-label .name[data-info], .legend-item[data-info], .stat .label[data-info]'
  );
  targets.forEach(el => {
    el.addEventListener('mouseenter', () => showInfoTooltip(el));
    el.addEventListener('mouseleave', hideInfoTooltip);
  });
}

/* ============================================================
   ВІДЕОКАРТА: шейдери
   ============================================================ */
const GL_VS = `#version 300 es
in vec2 p; void main(){ gl_Position = vec4(p, 0.0, 1.0); }`;

const GL_COMMON = `#version 300 es
precision highp float; precision highp int; precision highp sampler2D;
uniform sampler2D uS;
uniform int uL, uTiles;
int wrapS(int a) { return a < 0 ? a + uL : (a >= uL ? a - uL : a); }
ivec2 tileOrigin(int z) {                      // лівий нижній кут плитки зрізу z в атласі
  int ty = int((float(z) + 0.5) / float(uTiles));
  return ivec2((z - ty * uTiles) * uL, ty * uL);
}
int stAt(ivec2 t) { return int(texelFetch(uS, t, 0).r * 255.0 + 0.5); }
uint mix32(uint h) {
  h ^= h >> 16u; h *= 0x7feb352du;
  h ^= h >> 15u; h *= 0x846ca68bu;
  h ^= h >> 16u; return h;
}
float u01(uint h) { return float(h >> 8u) / 16777216.0; }
`;

/* Крок росту зерен (динаміка Глаубера–Метрополіса) для однієї шахової підґратки.
   Кандидат — стан випадкового сусіда; ΔE = (сусідів зі старим станом) − (сусідів із новим). */
const GL_FS_FLIP = GL_COMMON + `
uniform int uZ;              // 6 або 26
uniform ivec3 uColor;        // яку підґратку оновлюємо
uniform uint uKey, uPass;
uniform float uT, uMu;
uniform int uNSpec;          // стани 1..uNSpec — особливі (аномальний ріст); 0 — немає
out vec4 o;
void main(){
  ivec2 t = ivec2(gl_FragCoord.xy);
  int tx = t.x / uL, ty = t.y / uL;
  ivec3 v = ivec3(t.x - tx * uL, t.y - ty * uL, ty * uTiles + tx);
  int s = stAt(t);
  o = vec4(float(s) / 255.0, 0.0, 0.0, 1.0);
  if (v.z >= uL || s == 0) return;                       // поля атласу і частинки не змінюються
  bool mine = (uZ == 6)
    ? (((v.x + v.y + v.z) & 1) == uColor.x)
    : ((v.x & 1) == uColor.x && (v.y & 1) == uColor.y && (v.z & 1) == uColor.z);
  if (!mine) return;

  uint idx = uint((v.z * uL + v.y) * uL + v.x);
  uint h = mix32(mix32(idx ^ uKey) ^ (uPass * 0x9e3779b9u));
  int pick = int(h % uint(uZ));

  int xm = wrapS(v.x - 1), xp = wrapS(v.x + 1), ym = wrapS(v.y - 1), yp = wrapS(v.y + 1);
  ivec2 o0 = tileOrigin(v.z), om = tileOrigin(wrapS(v.z - 1)), op = tileOrigin(wrapS(v.z + 1));
  int nOld = 0, cand = s;
  int nb[26];
  if (uZ == 6) {
    nb[0] = stAt(o0 + ivec2(xp, v.y)); nb[1] = stAt(o0 + ivec2(xm, v.y));
    nb[2] = stAt(o0 + ivec2(v.x, yp)); nb[3] = stAt(o0 + ivec2(v.x, ym));
    nb[4] = stAt(op + ivec2(v.x, v.y)); nb[5] = stAt(om + ivec2(v.x, v.y));
  } else {
    int xs[3] = int[3](xm, v.x, xp);
    int ys[3] = int[3](ym, v.y, yp);
    int k = 0;
    for (int dz = 0; dz < 3; dz++) {
      ivec2 oz = dz == 0 ? om : (dz == 1 ? o0 : op);
      for (int dy = 0; dy < 3; dy++) for (int dx = 0; dx < 3; dx++) {
        if (dz == 1 && dy == 1 && dx == 1) continue;
        nb[k++] = stAt(oz + ivec2(xs[dx], ys[dy]));
      }
    }
  }
  cand = nb[pick];
  if (cand == s || cand == 0) return;                    // нема чого переймати
  int nCand = 0;
  for (int k = 0; k < 26; k++) {
    if (k >= uZ) break;
    if (nb[k] == s) nOld++; else if (nb[k] == cand) nCand++;
  }
  float dE = float(nOld - nCand);
  float pAcc = dE <= 0.0 ? 1.0 : (uT > 0.0 ? exp(-dE / uT) : 0.0);
  if (uNSpec > 0 && s > uNSpec && cand > uNSpec) pAcc *= uMu;   // межа між двома звичайними зернами
  if (u01(mix32(h ^ 0x68bc21ebu)) < pAcc) o.r = float(cand) / 255.0;
}`;

/* Крок обміну (динаміка Кавасакі) для однієї підґратки пар. Пара — вузол a і його сусід b
   уздовж осі uDir; пари одного проходу не мають спільних сусідів-учасників, тож рішення
   незалежні. Обидва вузли пари рахують те саме ΔE і беруть те саме випадкове число. */
const GL_FS_SWAP = GL_COMMON + `
uniform int uDir, uOff;      // вісь пари (0,1,2) і зсув уздовж неї (0..3)
uniform ivec2 uPar;          // парність двох інших координат
uniform uint uKey, uPass;
uniform float uT;
out vec4 o;
int stV(ivec3 v) { return stAt(tileOrigin(wrapS(v.z)) + ivec2(wrapS(v.x), wrapS(v.y))); }
void main(){
  ivec2 t = ivec2(gl_FragCoord.xy);
  int tx = t.x / uL, ty = t.y / uL;
  ivec3 v = ivec3(t.x - tx * uL, t.y - ty * uL, ty * uTiles + tx);
  int s = stAt(t);
  o = vec4(float(s) / 255.0, 0.0, 0.0, 1.0);
  if (v.z >= uL) return;
  int c = uDir == 0 ? v.x : (uDir == 1 ? v.y : v.z);
  ivec2 perp = uDir == 0 ? v.yz : (uDir == 1 ? v.xz : v.xy);
  if ((perp.x & 1) != uPar.x || (perp.y & 1) != uPar.y) return;
  int m = (c - uOff + 4) & 3;                            // L кратне 4
  if (m > 1) return;
  ivec3 e = uDir == 0 ? ivec3(1, 0, 0) : (uDir == 1 ? ivec3(0, 1, 0) : ivec3(0, 0, 1));
  ivec3 a = m == 0 ? v : v - e;
  a = ivec3(wrapS(a.x), wrapS(a.y), wrapS(a.z));
  ivec3 b = a + e;
  int sa = stV(a), sb = stV(b);
  if (sa == sb) return;
  int nAA = 0, nAB = 0, nBB = 0, nBA = 0;
  for (int k = 0; k < 6; k++) {
    ivec3 d = k == 0 ? ivec3(1,0,0) : k == 1 ? ivec3(-1,0,0) : k == 2 ? ivec3(0,1,0) : k == 3 ? ivec3(0,-1,0) : k == 4 ? ivec3(0,0,1) : ivec3(0,0,-1);
    if (d != e)  { int q = stV(a + d); if (q == sa) nAA++; else if (q == sb) nAB++; }
    if (d != -e) { int q = stV(b + d); if (q == sb) nBB++; else if (q == sa) nBA++; }
  }
  float dE = float(nAA + nBB - nAB - nBA);
  float pAcc = dE <= 0.0 ? 1.0 : (uT > 0.0 ? exp(-dE / uT) : 0.0);
  uint idx = uint((a.z * uL + a.y) * uL + a.x);
  uint h = mix32(mix32(idx ^ uKey) ^ (uPass * 0x9e3779b9u));
  if (u01(h) < pAcc) o.r = float(m == 0 ? sb : sa) / 255.0;
}`;

/* Вигляд куба: промінь іде крізь комірки (точний обхід Аманатідеса–Ву) до першої видимої.
   Видимість задають виріз кута і режим «прозорий» (видно лише частину станів). */
const GL_FS_VIEW = GL_COMMON + `
uniform sampler2D uPal;
uniform vec2 uRes;
uniform mat3 uRot;           // з системи куба в систему екрана
uniform float uScale;        // пікселів на комірку
uniform float uCut;          // частка ребра, вирізана з кута
uniform int uShow;           // 0 — усе; 1 — лише вибрані стани
uniform int uRule;           // який набір станів видно в режимі 1
uniform int uNSpec;
uniform vec3 uBg;
out vec4 o;
int stC(ivec3 c) { return stAt(tileOrigin(c.z) + c.xy); }
bool cutAway(ivec3 c) {
  float lim = float(uL) * (1.0 - uCut);
  return uCut > 0.0 && float(c.x) >= lim && float(c.y) >= lim && float(c.z) >= lim;
}
bool shown(int s) {
  if (uShow == 0) return true;
  if (uRule == 1) return s >= 1 && s <= uNSpec;          // особливі зерна
  if (uRule == 2) return s == 0;                          // частинки
  if (uRule == 3) return s == 1;                          // фаза A
  return (s % 7) == 1;                                    // кожна сьома орієнтація
}
bool visible(ivec3 c) {
  if (any(lessThan(c, ivec3(0))) || any(greaterThanEqual(c, ivec3(uL)))) return false;
  if (cutAway(c)) return false;
  return shown(stC(c));
}
void main(){
  float Lf = float(uL);
  vec2 px = (gl_FragCoord.xy - 0.5 * uRes) / uScale;       // у комірках, від центра
  mat3 Rt = transpose(uRot);
  vec3 dir = Rt * vec3(0.0, 0.0, -1.0);
  dir = mix(dir, vec3(1e-5), lessThan(abs(dir), vec3(1e-5)));   // без ділення на нуль
  vec3 org = Rt * vec3(px, 2.0 * Lf) + vec3(0.5 * Lf);
  vec3 inv = 1.0 / dir;
  vec3 t0 = (vec3(0.0) - org) * inv, t1 = (vec3(Lf) - org) * inv;
  vec3 tmin = min(t0, t1), tmax = max(t0, t1);
  float tEnter = max(max(tmin.x, tmin.y), tmin.z), tExit = min(min(tmax.x, tmax.y), tmax.z);
  o = vec4(uBg, 1.0);
  if (tEnter >= tExit) return;
  vec3 p = org + dir * (tEnter + 1e-4);
  ivec3 c = ivec3(clamp(floor(p), vec3(0.0), vec3(Lf - 1.0)));
  ivec3 stp = ivec3(sign(dir));
  vec3 tDelta = abs(inv);
  vec3 tNext = tEnter + ((vec3(c) + max(vec3(stp), 0.0)) - p) * inv;
  int axis = tmin.x >= tmin.y && tmin.x >= tmin.z ? 0 : (tmin.y >= tmin.z ? 1 : 2);
  float tHit = tEnter;
  bool hit = false;
  for (int i = 0; i < 420; i++) {
    if (visible(c)) { hit = true; break; }
    if (tNext.x <= tNext.y && tNext.x <= tNext.z) { tHit = tNext.x; tNext.x += tDelta.x; c.x += stp.x; axis = 0; }
    else if (tNext.y <= tNext.z)                  { tHit = tNext.y; tNext.y += tDelta.y; c.y += stp.y; axis = 1; }
    else                                          { tHit = tNext.z; tNext.z += tDelta.z; c.z += stp.z; axis = 2; }
    if (any(lessThan(c, ivec3(0))) || any(greaterThanEqual(c, ivec3(uL)))) break;
  }
  if (!hit) return;
  int s = stC(c);
  vec3 col = texelFetch(uPal, ivec2(s, 0), 0).rgb;
  // межі зерен: темна лінія там, де сусідня по грані комірка іншого стану або невидима
  vec3 hp = org + dir * tHit - vec3(c);                    // точка влучання всередині комірки, 0..1
  float ew = clamp(0.75 / uScale, 0.07, 0.5);
  ivec3 ua = axis == 0 ? ivec3(0,1,0) : ivec3(1,0,0);
  ivec3 va = axis == 2 ? ivec3(0,1,0) : ivec3(0,0,1);
  float fu = axis == 0 ? hp.y : hp.x, fv = axis == 2 ? hp.y : hp.z;
  float edge = 0.0;
  if (fu < ew)       { ivec3 n = c - ua; if (!visible(n) || stC(n) != s) edge = 1.0; }
  if (fu > 1.0 - ew) { ivec3 n = c + ua; if (!visible(n) || stC(n) != s) edge = 1.0; }
  if (fv < ew)       { ivec3 n = c - va; if (!visible(n) || stC(n) != s) edge = 1.0; }
  if (fv > 1.0 - ew) { ivec3 n = c + va; if (!visible(n) || stC(n) != s) edge = 1.0; }
  // освітлення за нормаллю грані
  vec3 nrm = vec3(0.0);
  if (axis == 0) nrm.x = -float(stp.x); else if (axis == 1) nrm.y = -float(stp.y); else nrm.z = -float(stp.z);
  vec3 nv = uRot * nrm;
  float light = 0.66 + 0.34 * max(0.0, dot(nv, normalize(vec3(-0.35, 0.60, 0.72))));
  float depth = clamp((tHit - tEnter) / (1.75 * Lf), 0.0, 1.0);
  col *= light * mix(1.0, 0.62, depth * float(uShow));
  col = mix(col, col * 0.38, edge * 0.85);
  o = vec4(col, 1.0);
}`;

/* ============================================================
   ВІДЕОКАРТА: клас симуляції
   ============================================================ */
class Potts3DGpu {
  static available() {
    if (Potts3DGpu._avail !== undefined) return Potts3DGpu._avail;
    let ok = false;
    try {
      const gl = document.createElement('canvas').getContext('webgl2');
      ok = !!gl;
      const lc = gl && gl.getExtension('WEBGL_lose_context');
      if (lc) lc.loseContext();
    } catch (e) { ok = false; }
    return (Potts3DGpu._avail = ok);
  }
  constructor(canvas) {
    this.canvas = canvas;
    const gl = canvas.getContext('webgl2', { antialias: false, alpha: false, preserveDrawingBuffer: false });
    if (!gl) throw new Error('WebGL2 недоступний');
    this.gl = gl;
    this.L = 0; this.passCount = 0; this.lost = false; this.tex = null;
    this.setup();
  }
  /* Програми, буфери й палітра. Викликається при створенні та після відновлення контексту. */
  setup() {
    const gl = this.gl;
    const mk = (type, src) => { const s = gl.createShader(type); gl.shaderSource(s, src); gl.compileShader(s);
      if (!gl.getShaderParameter(s, gl.COMPILE_STATUS)) throw new Error(gl.getShaderInfoLog(s) || 'шейдер не скомпільовано'); return s; };
    const prog = fs => { const p = gl.createProgram();
      gl.attachShader(p, mk(gl.VERTEX_SHADER, GL_VS)); gl.attachShader(p, mk(gl.FRAGMENT_SHADER, fs));
      gl.bindAttribLocation(p, 0, 'p');
      gl.linkProgram(p); if (!gl.getProgramParameter(p, gl.LINK_STATUS)) throw new Error(gl.getProgramInfoLog(p) || 'програму не зібрано');
      const cache = {}; p._loc = n => (n in cache ? cache[n] : (cache[n] = gl.getUniformLocation(p, n))); return p; };
    this.pFlip = prog(GL_FS_FLIP); this.pSwap = prog(GL_FS_SWAP); this.pView = prog(GL_FS_VIEW);
    this.vao = gl.createVertexArray(); gl.bindVertexArray(this.vao);
    const buf = gl.createBuffer(); gl.bindBuffer(gl.ARRAY_BUFFER, buf);
    gl.bufferData(gl.ARRAY_BUFFER, new Float32Array([-1,-1, 3,-1, -1,3]), gl.STATIC_DRAW);
    gl.enableVertexAttribArray(0); gl.vertexAttribPointer(0, 2, gl.FLOAT, false, 0, 0);
    this.fbo = gl.createFramebuffer();
    this.texPal = gl.createTexture();
    gl.bindTexture(gl.TEXTURE_2D, this.texPal);
    gl.texStorage2D(gl.TEXTURE_2D, 1, gl.RGBA8, 256, 1);
    this.texParams();
    gl.pixelStorei(gl.UNPACK_ALIGNMENT, 1); gl.pixelStorei(gl.PACK_ALIGNMENT, 1);
    gl.disable(gl.DITHER);                             // стани — точні цілі числа в каналі, згладжування їх псує
    gl.disable(gl.BLEND); gl.disable(gl.DEPTH_TEST);
  }
  /* Після відновлення втраченого контексту всі об'єкти WebGL створюються заново. */
  rebuild(L) {
    this.tex = null; this.texFrame = null;
    this.setup();
    this.resize(L);
    this.lost = false;
  }
  texParams() {
    const gl = this.gl;
    for (const p of [gl.TEXTURE_MIN_FILTER, gl.TEXTURE_MAG_FILTER]) gl.texParameteri(gl.TEXTURE_2D, p, gl.NEAREST);
    for (const p of [gl.TEXTURE_WRAP_S, gl.TEXTURE_WRAP_T]) gl.texParameteri(gl.TEXTURE_2D, p, gl.CLAMP_TO_EDGE);
  }
  /* Нові текстури під куб L³. field — Uint8Array(W·H) в розкладці атласу. */
  resize(L) {
    const gl = this.gl;
    if (this.tex) { for (const t of this.tex) gl.deleteTexture(t); gl.deleteTexture(this.texFrame); this.tex = null; }
    this.L = 0;                                        // до успішного завершення розмір вважається невизначеним
    const tiles = Math.ceil(Math.sqrt(L)), W = tiles * L, H = Math.ceil(L / tiles) * L;
    if (Math.max(W, H) > gl.getParameter(gl.MAX_TEXTURE_SIZE)) throw new Error('текстура ' + W + '×' + H + ' завелика для цієї відеокарти');
    this.tiles = tiles; this.W = W; this.H = H;
    const mkTex = fmt => { const t = gl.createTexture(); gl.bindTexture(gl.TEXTURE_2D, t);
      gl.texStorage2D(gl.TEXTURE_2D, 1, fmt, this.W, this.H); this.texParams(); return t; };
    this.tex = [mkTex(gl.RGBA8), mkTex(gl.RGBA8)];
    this.texFrame = mkTex(gl.R8);                     // кадр історії для повзунка часу
    this.cur = 0;
    this.rgba = new Uint8Array(this.W * this.H * 4);
    // у ці текстури відеокарта має вміти малювати: перевіряємо обидві
    gl.bindFramebuffer(gl.FRAMEBUFFER, this.fbo);
    for (const t of this.tex) {
      gl.framebufferTexture2D(gl.FRAMEBUFFER, gl.COLOR_ATTACHMENT0, gl.TEXTURE_2D, t, 0);
      if (gl.checkFramebufferStatus(gl.FRAMEBUFFER) !== gl.FRAMEBUFFER_COMPLETE) throw new Error('буфер кадру неповний');
    }
    gl.bindFramebuffer(gl.FRAMEBUFFER, null);
    this.L = L;
  }
  /* Чекає, доки відеокарта виконає всі надіслані проходи (потрібно для заміру швидкості). */
  sync() {
    const gl = this.gl;
    gl.bindFramebuffer(gl.FRAMEBUFFER, this.fbo);
    gl.framebufferTexture2D(gl.FRAMEBUFFER, gl.COLOR_ATTACHMENT0, gl.TEXTURE_2D, this.tex[this.cur], 0);
    gl.readPixels(0, 0, 1, 1, gl.RGBA, gl.UNSIGNED_BYTE, this.rgba.subarray(0, 4));
  }
  atlasIndex(x, y, z) {
    const L = this.L, ty = Math.floor(z / this.tiles), tx = z - ty * this.tiles;
    return (ty * L + y) * this.W + tx * L + x;
  }
  upload(atlasR) {
    const gl = this.gl, n = this.W * this.H, buf = this.rgba;
    for (let i = 0; i < n; i++) { buf[4 * i] = atlasR[i]; buf[4 * i + 3] = 255; }
    gl.bindTexture(gl.TEXTURE_2D, this.tex[this.cur]);
    gl.texSubImage2D(gl.TEXTURE_2D, 0, 0, 0, this.W, this.H, gl.RGBA, gl.UNSIGNED_BYTE, buf);
  }
  /* Зчитує поточний стан у atlasR (Uint8Array W·H). */
  download(atlasR) {
    const gl = this.gl, n = this.W * this.H, buf = this.rgba;
    gl.bindFramebuffer(gl.FRAMEBUFFER, this.fbo);
    gl.framebufferTexture2D(gl.FRAMEBUFFER, gl.COLOR_ATTACHMENT0, gl.TEXTURE_2D, this.tex[this.cur], 0);
    if (gl.isContextLost()) return atlasR;            // контекст утрачено: лишаємо останнє зчитане поле
    gl.readPixels(0, 0, this.W, this.H, gl.RGBA, gl.UNSIGNED_BYTE, buf);
    for (let i = 0; i < n; i++) atlasR[i] = buf[4 * i];
    return atlasR;
  }
  uploadFrame(atlasR) {
    const gl = this.gl;
    gl.bindTexture(gl.TEXTURE_2D, this.texFrame);
    gl.texSubImage2D(gl.TEXTURE_2D, 0, 0, 0, this.W, this.H, gl.RED, gl.UNSIGNED_BYTE, atlasR);
  }
  setPalette(rgba256) {
    const gl = this.gl;
    gl.bindTexture(gl.TEXTURE_2D, this.texPal);
    gl.texSubImage2D(gl.TEXTURE_2D, 0, 0, 0, 256, 1, gl.RGBA, gl.UNSIGNED_BYTE, rgba256);
  }
  begin(prog) {
    const gl = this.gl, U = prog._loc;
    gl.useProgram(prog); gl.bindVertexArray(this.vao);
    gl.bindFramebuffer(gl.FRAMEBUFFER, this.fbo);
    gl.framebufferTexture2D(gl.FRAMEBUFFER, gl.COLOR_ATTACHMENT0, gl.TEXTURE_2D, this.tex[1 - this.cur], 0);
    gl.viewport(0, 0, this.W, this.H);
    gl.activeTexture(gl.TEXTURE0); gl.bindTexture(gl.TEXTURE_2D, this.tex[this.cur]);
    gl.uniform1i(U('uS'), 0); gl.uniform1i(U('uL'), this.L); gl.uniform1i(U('uTiles'), this.tiles);
    return U;
  }
  end() { this.gl.drawArrays(this.gl.TRIANGLES, 0, 3); this.cur = 1 - this.cur; this.passCount++; }
  /* Один прохід росту зерен: color — [a,b,c] підґратка. */
  flipPass(P, color) {
    const gl = this.gl, U = this.begin(this.pFlip);
    gl.uniform1i(U('uZ'), P.Z); gl.uniform3i(U('uColor'), color[0], color[1], color[2]);
    gl.uniform1ui(U('uKey'), P.key); gl.uniform1ui(U('uPass'), this.passCount >>> 0);
    gl.uniform1f(U('uT'), P.T); gl.uniform1f(U('uMu'), P.mu); gl.uniform1i(U('uNSpec'), P.nSpec);
    this.end();
  }
  /* Один прохід обміну: dir — вісь, off — зсув 0..3, par — [p1,p2]. */
  swapPass(P, dir, off, par) {
    const gl = this.gl, U = this.begin(this.pSwap);
    gl.uniform1i(U('uDir'), dir); gl.uniform1i(U('uOff'), off); gl.uniform2i(U('uPar'), par[0], par[1]);
    gl.uniform1ui(U('uKey'), P.key); gl.uniform1ui(U('uPass'), this.passCount >>> 0);
    gl.uniform1f(U('uT'), P.T);
    this.end();
  }
  /* Малює куб на полотні. V — параметри вигляду; frame=true — з текстури кадру історії. */
  draw(V, frame) {
    const gl = this.gl, U = this.pView._loc;
    gl.useProgram(this.pView); gl.bindVertexArray(this.vao);
    gl.bindFramebuffer(gl.FRAMEBUFFER, null);
    gl.viewport(0, 0, this.canvas.width, this.canvas.height);
    gl.activeTexture(gl.TEXTURE0); gl.bindTexture(gl.TEXTURE_2D, frame ? this.texFrame : this.tex[this.cur]);
    gl.activeTexture(gl.TEXTURE1); gl.bindTexture(gl.TEXTURE_2D, this.texPal);
    gl.uniform1i(U('uS'), 0); gl.uniform1i(U('uPal'), 1);
    gl.uniform1i(U('uL'), this.L); gl.uniform1i(U('uTiles'), this.tiles);
    gl.uniform2f(U('uRes'), this.canvas.width, this.canvas.height);
    gl.uniformMatrix3fv(U('uRot'), false, V.rot);
    gl.uniform1f(U('uScale'), V.scale); gl.uniform1f(U('uCut'), V.cut);
    gl.uniform1i(U('uShow'), V.show); gl.uniform1i(U('uRule'), V.rule); gl.uniform1i(U('uNSpec'), V.nSpec);
    gl.uniform3f(U('uBg'), V.bg[0], V.bg[1], V.bg[2]);
    gl.drawArrays(gl.TRIANGLES, 0, 3);
    gl.activeTexture(gl.TEXTURE0);
  }
}

/* ============================================================
   ПРОЦЕСОР: ті самі правила, що й у шейдерах, але на масиві в пам'яті.
   Поле зберігається лінійно: індекс (z·L + y)·L + x. Вузли однієї
   підґратки не є сусідами, тому їх можна оновлювати на місці.
   Випадкові числа — xorshift32 (на відеокарті — хеш від номера вузла),
   тож окремі прогони на процесорі й відеокарті не збігаються комірка
   в комірку, але підкоряються тим самим правилам.
   ============================================================ */
class Potts3DCpu {
  constructor() { this.L = 0; this.passCount = 0; this.rs = 0x9e3779b9; }
  resize(L) {
    this.L = L; this.N = L * L * L;
    this.lin = new Uint8Array(this.N);
    this.m = new Int32Array(L); this.p = new Int32Array(L);          // сусідні координати з періодичним замиканням
    for (let i = 0; i < L; i++) { this.m[i] = i === 0 ? L - 1 : i - 1; this.p[i] = i === L - 1 ? 0 : i + 1; }
    this.nb = new Uint8Array(26); this.rows = new Int32Array(9);
  }
  seed(k) { this.rs = (k | 0) || 0x9e3779b9; this.passCount = 0; }
  fromAtlas(A) {
    const L = this.L, lin = this.lin;
    for (let z = 0; z < L; z++) for (let y = 0; y < L; y++) {
      const src = atlasIndex(0, y, z);
      lin.set(A.subarray(src, src + L), (z * L + y) * L);
    }
  }
  toAtlas(A) {
    const L = this.L, lin = this.lin;
    for (let z = 0; z < L; z++) for (let y = 0; y < L; y++) {
      const o = (z * L + y) * L;
      A.set(lin.subarray(o, o + L), atlasIndex(0, y, z));
    }
    return A;
  }
  /* Один прохід росту зерен для підґратки color. */
  flipPass(P, color) {
    const L = this.L, LL = L * L, lin = this.lin, xm = this.m, xp = this.p, nb = this.nb, rows = this.rows;
    const Z = P.Z, T = P.T, mu = P.mu, ns = P.nSpec, six = Z === 6;
    let rs = this.rs;
    for (let z = 0; z < L; z++) {
      if (!six && (z & 1) !== color[2]) continue;
      const zc = z * LL, zm = xm[z] * LL, zp = xp[z] * LL;
      for (let y = 0; y < L; y++) {
        if (!six && (y & 1) !== color[1]) continue;
        const yc = y * L, ym = xm[y] * L, yp = xp[y] * L;
        const x0 = six ? ((color[0] + y + z) & 1) : color[0];     // (x + y + z) непарність = color[0]
        if (!six) {
          rows[0] = zm + ym; rows[1] = zm + yc; rows[2] = zm + yp;
          rows[3] = zc + ym; rows[4] = zc + yc; rows[5] = zc + yp;
          rows[6] = zp + ym; rows[7] = zp + yc; rows[8] = zp + yp;
        }
        for (let x = x0; x < L; x += 2) {
          const i = zc + yc + x, s = lin[i];
          if (s === 0) continue;
          const xl = xm[x], xr = xp[x];
          let n = 0;
          if (six) {
            nb[0] = lin[zc + yc + xr]; nb[1] = lin[zc + yc + xl];
            nb[2] = lin[zc + yp + x];  nb[3] = lin[zc + ym + x];
            nb[4] = lin[zp + yc + x];  nb[5] = lin[zm + yc + x];
            n = 6;
          } else {
            for (let r = 0; r < 9; r++) {
              const b = rows[r];
              nb[n++] = lin[b + xl];
              if (r !== 4) nb[n++] = lin[b + x];
              nb[n++] = lin[b + xr];
            }
          }
          rs ^= rs << 13; rs ^= rs >>> 17; rs ^= rs << 5;
          const cand = nb[(rs >>> 0) % n];
          if (cand === s || cand === 0) continue;
          let nOld = 0, nCand = 0;
          for (let k = 0; k < n; k++) { const v = nb[k]; if (v === s) nOld++; else if (v === cand) nCand++; }
          const dE = nOld - nCand;
          let pAcc = dE <= 0 ? 1 : (T > 0 ? Math.exp(-dE / T) : 0);
          if (ns > 0 && s > ns && cand > ns) pAcc *= mu;
          if (pAcc >= 1) { lin[i] = cand; continue; }
          if (pAcc <= 0) continue;
          rs ^= rs << 13; rs ^= rs >>> 17; rs ^= rs << 5;
          if ((rs >>> 0) / 4294967296 < pAcc) lin[i] = cand;
        }
      }
    }
    this.rs = rs; this.passCount++;
  }
  /* Один прохід обміну: пари (a, a + e_dir), a[dir] ≡ off (mod 4), парність двох інших координат — par. */
  swapPass(P, dir, off, par) {
    const L = this.L, LL = L * L, lin = this.lin, xm = this.m, xp = this.p, T = P.T;
    let rs = this.rs;
    const c = [0, 0, 0];
    const u = dir === 0 ? 1 : 0, v = dir === 2 ? 1 : 2;              // дві інші осі, як у шейдері
    const idx = (x, y, z) => z * LL + y * L + x;
    for (let cv = par[1]; cv < L; cv += 2) for (let cu = par[0]; cu < L; cu += 2) for (let cd = off; cd < L; cd += 4) {
      c[dir] = cd; c[u] = cu; c[v] = cv;
      const ax = c[0], ay = c[1], az = c[2];
      const bx = dir === 0 ? xp[ax] : ax, by = dir === 1 ? xp[ay] : ay, bz = dir === 2 ? xp[az] : az;
      const ia = idx(ax, ay, az), ib = idx(bx, by, bz);
      const sa = lin[ia], sb = lin[ib];
      if (sa === sb) continue;
      let nAA = 0, nAB = 0, nBB = 0, nBA = 0, q;
      // сусіди a (крім b)
      if (dir !== 0) { q = lin[idx(xp[ax], ay, az)]; if (q === sa) nAA++; else if (q === sb) nAB++; }
      q = lin[idx(xm[ax], ay, az)]; if (q === sa) nAA++; else if (q === sb) nAB++;
      if (dir !== 1) { q = lin[idx(ax, xp[ay], az)]; if (q === sa) nAA++; else if (q === sb) nAB++; }
      q = lin[idx(ax, xm[ay], az)]; if (q === sa) nAA++; else if (q === sb) nAB++;
      if (dir !== 2) { q = lin[idx(ax, ay, xp[az])]; if (q === sa) nAA++; else if (q === sb) nAB++; }
      q = lin[idx(ax, ay, xm[az])]; if (q === sa) nAA++; else if (q === sb) nAB++;
      // сусіди b (крім a)
      q = lin[idx(xp[bx], by, bz)]; if (q === sb) nBB++; else if (q === sa) nBA++;
      if (dir !== 0) { q = lin[idx(xm[bx], by, bz)]; if (q === sb) nBB++; else if (q === sa) nBA++; }
      q = lin[idx(bx, xp[by], bz)]; if (q === sb) nBB++; else if (q === sa) nBA++;
      if (dir !== 1) { q = lin[idx(bx, xm[by], bz)]; if (q === sb) nBB++; else if (q === sa) nBA++; }
      q = lin[idx(bx, by, xp[bz])]; if (q === sb) nBB++; else if (q === sa) nBA++;
      if (dir !== 2) { q = lin[idx(bx, by, xm[bz])]; if (q === sb) nBB++; else if (q === sa) nBA++; }
      const dE = nAA + nBB - nAB - nBA;
      if (dE > 0) {
        if (!(T > 0)) continue;
        rs ^= rs << 13; rs ^= rs >>> 17; rs ^= rs << 5;
        if ((rs >>> 0) / 4294967296 >= Math.exp(-dE / T)) continue;
      }
      lin[ia] = sb; lin[ib] = sa;
    }
    this.rs = rs; this.passCount++;
  }
}

/* ============================================================
   СТАН
   ============================================================ */
const $ = id => document.getElementById(id);
const cssv = n => getComputedStyle(document.documentElement).getPropertyValue(n).trim();

const SPEEDS = [0.25, 0.5, 1, 2, 4, 8, 16];          // множник темпу показу; 1× = 1 MCS на кадр
const N_SPEC = 3;                                     // особливих орієнтацій в аномальному рості (при малому Q — менше)
const T_PRE = 20;                                     // MCS підготовчого відпалу перед аномальним ростом
const TC_TWO = 2.2558;                                // T_c двостанової моделі на простій кубічній ґратці, J/k_B
const HIST_BINS = 24, HIST_MAX = 4;                   // розподіл хорд: l/ℓ від 0 до 4
const FRAME_BUDGET = 96 * 1024 * 1024;                // пам'ять на знімки історії
const HIST_CAP = 3000;                                // записів історії величин; далі — прорідження
const Q_MIN_ABN = 4;                                  // аномальний ріст: щонайменше одна особлива і три звичайні орієнтації

const state = {
  scen: 'normal',
  backend: 'auto',         // 'auto' | 'gpu' | 'cpu' — вибір користувача
  active: 'cpu',           // чим рахуємо насправді
  palette: null,
  mode: 'grain', Z: 26,
  L: 96, Q: 200, T: 1.0, mu: 0.05, fp: 6, c: 50, psize: 3,
  speedIdx: 2,
  running: false, paramsLocked: false, stopReason: '',
  time: 0,                 // MCS
  key: 1,
  passes: [], passPos: 0,  // черга проходів поточного MCS
  passAcc: 0, budget: 4,
  field: null,             // Uint8Array(W·H) — останнє зчитане поле в розкладці атласу
  hist: { t: [], ell: [], B: [], x: [], chord: [], over: [] },
  histTail: false, histDt: 0,                           // тимчасовий останній запис і крок постійних записів
  cur: null,               // величини останнього вимірювання
  nStates: 0, measMs: 0,
  ellView: 'ell',          // 'ell' — ℓ(t); 'pow' — ℓ² − ℓ₀² (для двох фаз ℓ³ − ℓ₀³)
  bench: null,             // замір швидкості для «Авто»
  frames: [], frameTimes: [], frameStats: [], frameIdx: null,
  frameInterval: 0, frameNext: 0, frameTail: false,     // сітка кадрів за модельним часом
  view: { yaw: -0.62, pitch: 0.48, cut: 0, show: 0 },
  hover: null,
  needsRedraw: true, needsView: true
};
let gpu = null;                    // контекст WebGL2: рахує (якщо обрано) і малює куб
const gpuReady = () => !!gpu && !gpu.lost;
const cpu = new Potts3DCpu();      // розрахунок на процесорі
const geo = { L: 0, tiles: 1, W: 1, H: 1 };
function setGeometry(L) {
  geo.L = L; geo.tiles = Math.ceil(Math.sqrt(L));
  geo.W = geo.tiles * L; geo.H = Math.ceil(L / geo.tiles) * L;
}
function atlasIndex(x, y, z) {
  const ty = Math.floor(z / geo.tiles), tx = z - ty * geo.tiles;
  return (ty * geo.L + y) * geo.W + tx * geo.L + x;
}
const onGpu = () => state.active === 'gpu';
let cpuDirty = false;              // поле процесора змінилось і ще не перенесене в state.field
function syncCpuField() { if (!onGpu() && cpuDirty) { cpu.toAtlas(state.field); cpuDirty = false; } }

const twoPhase = () => state.mode === 'two';
// особливі орієнтації — не більше чверті від Q, щоб лишалася звичайна матриця (тому Q ≥ 4)
const nSpec = () => (state.mode === 'abnormal' ? Math.min(N_SPEC, Math.floor(state.Q / 4)) : 0);
const qEff = () => (twoPhase() ? 2 : state.Q);
const zEff = () => (twoPhase() ? 6 : state.Z);
const passesPerMCS = () => (twoPhase() ? 48 : (zEff() === 6 ? 2 : 8));

/* ============================================================
   ВИПАДКОВІ ЧИСЛА (для початкового стану й порядку проходів)
   ============================================================ */
let _seed = (Date.now() ^ (Math.random() * 0x7fffffff)) >>> 0;
function rng() {
  let t = (_seed = (_seed + 0x6D2B79F5) >>> 0);
  t = Math.imul(t ^ (t >>> 15), t | 1);
  t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
  return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
}
const rnd = n => Math.floor(rng() * n);
function shuffle(a) { for (let i = a.length - 1; i > 0; i--) { const j = rnd(i + 1); const t = a[i]; a[i] = a[j]; a[j] = t; } return a; }

/* ============================================================
   ПАЛІТРА
   ============================================================ */
function hsl2rgb(h, s, l) {
  h /= 360;
  const q = l < 0.5 ? l * (1 + s) : l + s - l * s, p = 2 * l - q;
  const f = t => { if (t < 0) t += 1; if (t > 1) t -= 1;
    if (t < 1/6) return p + (q - p) * 6 * t; if (t < 1/2) return q;
    if (t < 2/3) return p + (q - p) * (2/3 - t) * 6; return p; };
  return [Math.round(f(h + 1/3) * 255), Math.round(f(h) * 255), Math.round(f(h - 1/3) * 255)];
}
function buildPalette() {
  const pal = new Uint8Array(256 * 4);
  const set = (i, r, g, b) => { pal[4*i] = r; pal[4*i+1] = g; pal[4*i+2] = b; pal[4*i+3] = 255; };
  set(0, 30, 30, 33);                                              // частинка / пора
  for (let s = 1; s < 256; s++) {
    const [r, g, b] = hsl2rgb((s * 137.508) % 360, 0.62 + 0.12 * ((s * 7) % 3) / 2, 0.46 + 0.14 * ((s * 5) % 4) / 3);
    set(s, r, g, b);
  }
  if (state.mode === 'abnormal') { const dark = [[24, 24, 27], [74, 74, 82], [52, 38, 62]]; for (let k = 1; k <= nSpec(); k++) set(k, ...dark[k - 1]); }
  if (twoPhase()) { set(1, 0, 102, 204); set(2, 236, 198, 96); }
  return pal;
}

/* ============================================================
   ПОЧАТКОВИЙ СТАН
   ============================================================ */
function buildField() {
  const L = state.L, W = geo.W, H = geo.H, N = L * L * L;
  const A = new Uint8Array(W * H);
  const at = atlasIndex;
  if (twoPhase()) {
    const nA = Math.round(N * state.c / 100);
    const flat = new Uint8Array(N); flat.fill(2); flat.fill(1, 0, nA);
    for (let i = N - 1; i > 0; i--) { const j = rnd(i + 1); const t = flat[i]; flat[i] = flat[j]; flat[j] = t; }
    let i = 0;
    for (let z = 0; z < L; z++) for (let y = 0; y < L; y++) { const row = at(0, y, z); for (let x = 0; x < L; x++) A[row + x] = flat[i++]; }
    return A;
  }
  const Q = state.Q;
  for (let z = 0; z < L; z++) for (let y = 0; y < L; y++) { const row = at(0, y, z); for (let x = 0; x < L; x++) A[row + x] = 1 + rnd(Q); }
  if (state.mode === 'pinned' && state.fp > 0) {
    const target = Math.round(N * state.fp / 100);
    let placed = 0, guard = 0; const PS = state.psize;
    while (placed < target && guard++ < 4 * N) {
      const x0 = rnd(L), y0 = rnd(L), z0 = rnd(L);
      for (let dz = 0; dz < PS; dz++) for (let dy = 0; dy < PS; dy++) for (let dx = 0; dx < PS; dx++) {
        const i = at((x0 + dx) % L, (y0 + dy) % L, (z0 + dz) % L);
        if (A[i] !== 0) { A[i] = 0; placed++; }
      }
    }
  }
  return A;
}

/* Усі проходи одного MCS (у фіксованому порядку). */
function allPasses() {
  const list = [];
  if (twoPhase()) {
    for (let d = 0; d < 3; d++) for (let o = 0; o < 4; o++) for (let p = 0; p < 4; p++) list.push([d, o, p & 1, p >> 1]);
  } else if (zEff() === 6) { list.push([0, 0, 0], [1, 0, 0]); }
  else { for (let k = 0; k < 8; k++) list.push([k & 1, (k >> 1) & 1, (k >> 2) & 1]); }
  return list;
}
function newPasses() { state.passes = shuffle(allPasses()); state.passPos = 0; }

/* Виконує n проходів; час росте на 1/passesPerMCS за прохід. */
function advance(n) {
  const P = { Z: zEff(), T: state.T, mu: state.mu, nSpec: nSpec(), key: state.key };
  const two = twoPhase(), per = passesPerMCS(), sim = onGpu() ? gpu : cpu;
  if (!onGpu()) cpuDirty = true;
  for (let k = 0; k < n; k++) {
    if (state.passPos >= state.passes.length) newPasses();
    const a = state.passes[state.passPos++];
    if (two) sim.swapPass(P, a[0], a[1], [a[2], a[3]]);
    else { P.mu = (P.nSpec > 0 && state.time < T_PRE) ? 1 : state.mu; sim.flipPass(P, a); }
    state.time += 1 / per;
    if (!onGpu()) cpuDirty = true;
    // кадр історії точно на сітці модельного часу (разом із вимірюванням)
    if (state.running && state.frameInterval > 0 && state.time >= state.frameNext - 1e-9) measure();
  }
}

/* Короткий замір для «Авто»: на слабкій або програмній відеокарті WebGL2 буває повільнішим
   за процесор, тому міряємо обидві гілки на поточному полі й лишаємо швидшу. Замір
   повторюється лише для нового розміру куба чи іншого набору проходів. Поле після заміру
   зіпсоване — doReset завантажує його заново. Процесор на початковому, повністю
   невпорядкованому полі працює найповільніше: далі більшість комірок лежить усередині
   зерен, і він пришвидшується, а час відеокарти від стану поля не залежить. */
function benchmarkBackends(key) {
  const P = { Z: zEff(), T: state.T, mu: 1, nSpec: 0, key: 0x51ed270b };
  const two = twoPhase(), per = passesPerMCS(), list = allPasses();
  const run = (sim, a) => (two ? sim.swapPass(P, a[0], a[1], [a[2], a[3]]) : sim.flipPass(P, a));
  // процесор: до одного MCS, але не довше ~60 мс
  cpu.fromAtlas(state.field);
  let nC = 0; const t0 = performance.now();
  do { run(cpu, list[nC % per]); nC++; } while (nC < per && performance.now() - t0 < 60);
  const cpuMs = (performance.now() - t0) / nC * per;
  // відеокарта: прогрів (компіляція шейдера, перший запуск), далі проходи з примусовим очікуванням
  gpu.upload(state.field);
  run(gpu, list[0]); gpu.sync();
  let nG = 2; const t1 = performance.now();
  run(gpu, list[0]); run(gpu, list[1 % per]); gpu.sync();
  let gpuMs = (performance.now() - t1) / nG * per;
  if (performance.now() - t1 < 80) {                 // швидка відеокарта: довший замір точніший
    nG = Math.max(per, 16); const t2 = performance.now();
    for (let k = 0; k < nG; k++) run(gpu, list[k % per]);
    gpu.sync();
    gpuMs = (performance.now() - t2) / nG * per;
  }
  gpu.passCount = 0;
  return { key, cpuMs, gpuMs };
}
/* Чим рахувати: «CPU» — процесор; «GPU» — відеокарта, якщо вона є; «Авто» — швидше з двох. */
function pickBackend() {
  if (state.backend === 'cpu' || !gpuReady()) return 'cpu';
  if (state.backend === 'gpu') return 'gpu';
  const key = state.L + '_' + (twoPhase() ? 'swap' : zEff());
  if (!state.bench || state.bench.key !== key) state.bench = benchmarkBackends(key);
  return state.bench.gpuMs > state.bench.cpuMs ? 'cpu' : 'gpu';
}

function doReset() {
  state.running = false; state.stopReason = '';
  hideDone();
  setGeometry(state.L);
  if (gpuReady() && gpu.L !== state.L) {
    try { gpu.resize(state.L); }
    catch (e) { gpuFailed(e, 'Відеокарта не змогла створити текстури для куба ' + state.L + '³ — рахує процесор'); }
  }
  if (cpu.L !== state.L) cpu.resize(state.L);
  state.key = ((Math.random() * 0xffffffff) >>> 0) || 1;
  state.time = 0; state.passAcc = 0; state.budget = 4;
  newPasses();
  state.field = buildField();
  state.palette = buildPalette();
  try { state.active = pickBackend(); }
  catch (e) { gpuFailed(e, 'Відеокарта не впоралася з розрахунком — рахує процесор'); state.active = 'cpu'; }
  if (gpuReady()) gpu.passCount = 0;
  if (onGpu()) gpu.upload(state.field);
  else { cpu.fromAtlas(state.field); cpu.seed(state.key); cpuDirty = false; }
  if (gpuReady()) gpu.setPalette(state.palette);
  updateBackendBadge();
  state.hist = { t: [], ell: [], B: [], x: [], chord: [], over: [] };
  state.histTail = false; state.histDt = 0; state.cur = null;
  state.frames = []; state.frameTimes = []; state.frameStats = []; state.frameIdx = null;
  state.frameInterval = 0; state.frameNext = 0; state.frameTail = false;
  state.hover = null;
  if (state.view.show === 1 && state.mode === 'pinned' && state.fp === 0) state.view.show = 0;
  measure(true);
  updateScrubberUI(); updateStatusPill();
  state.needsRedraw = true;
}

/* ============================================================
   ВИМІРЮВАННЯ (на процесорі, з поля, зчитаного з відеокарти)
   ============================================================ */
const meas = { L: 0, lin: null, flt: null, runs: null, cnt: new Uint32Array(256) };
function measBuffers(L) {
  if (meas.L !== L) {
    meas.L = L; meas.lin = new Uint8Array(L * L * L); meas.flt = new Uint8Array(L * L * L);
    meas.runs = new Uint32Array(L + 1);
  }
  return meas;
}
/* Фільтр теплового шуму для двофазної структури: комірка отримує стан більшості серед себе
   і шести найближчих сусідів (сім голосів, два стани — нічиєї не буває). Застосовується лише
   до копії поля для статистики; саме поле і його динаміка не змінюються. */
function majorityFilter(src, dst, L) {
  const LL = L * L;
  for (let z = 0; z < L; z++) {
    const zc = z * LL, zm = (z === 0 ? L - 1 : z - 1) * LL, zp = (z === L - 1 ? 0 : z + 1) * LL;
    for (let y = 0; y < L; y++) {
      const yc = y * L, ym = (y === 0 ? L - 1 : y - 1) * L, yp = (y === L - 1 ? 0 : y + 1) * L;
      const row = zc + yc;
      for (let x = 0; x < L; x++) {
        const xl = x === 0 ? L - 1 : x - 1, xr = x === L - 1 ? 0 : x + 1;
        // стани 1 і 2: (s & 1) — голос за стан 1
        const a = (src[row + x] & 1) + (src[row + xl] & 1) + (src[row + xr] & 1) +
                  (src[zc + ym + x] & 1) + (src[zc + yp + x] & 1) + (src[zm + yc + x] & 1) + (src[zp + yc + x] & 1);
        dst[row + x] = a >= 4 ? 1 : 2;
      }
    }
  }
}
/* Хорди однієї прямої (L комірок від b з кроком st, із періодичним замиканням): відрізки
   між сусідніми межами зерен. Комірки частинок (стан 0) пропускаються і в довжину не входять:
   якщо по обидва боки частинки те саме зерно, хорда триває, якщо різні — там межа.
   Пряма без жодної межі дає одну хорду з усіх її комірок, що не є частинками.
   only > 0 — рахувати лише хорди цього стану (для двофазної структури — фази A). */
function lineChords(S, b, st, L, runs, only) {
  let prev = 0;
  for (let k = L - 1; k >= 0; k--) { const s = S[b + k * st]; if (s !== 0) { prev = s; break; } }
  if (prev === 0) return;                                            // на прямій самі частинки
  let start = -1, cells = 0;
  for (let k = 0; k < L; k++) {
    const s = S[b + k * st];
    if (s === 0) continue;
    if (s !== prev) { start = k; break; }
    cells++;
  }
  if (start < 0) { if (!only || prev === only) runs[cells]++; return; }
  let len = 0, cur = S[b + start * st];
  for (let k = 0; k < L; k++) {
    let j = start + k; if (j >= L) j -= L;
    const s = S[b + j * st];
    if (s === 0) continue;
    if (s === cur) len++; else { if (!only || cur === only) runs[len]++; cur = s; len = 1; }
  }
  if (!only || cur === only) runs[len]++;
}

function measure(fresh, force) {
  if (!fresh && !onGpu()) cpuDirty = true;
  const L = state.L, LL = L * L, N = L * LL;
  const A = fresh ? state.field : (onGpu() ? gpu.download(state.field) : (syncCpuField(), state.field));
  const tm0 = performance.now();                       // зчитування з відеокарти сюди не входить: воно чекає на вже надіслані кроки
  const M = measBuffers(L), lin = M.lin, cnt = M.cnt, runs = M.runs;
  for (let z = 0; z < L; z++) for (let y = 0; y < L; y++) {
    const src = atlasIndex(0, y, z);
    lin.set(A.subarray(src, src + L), (z * L + y) * L);
  }
  // склад і число наявних орієнтацій — із самого поля, без фільтра
  cnt.fill(0);
  for (let i = 0; i < N; i++) cnt[lin[i]]++;
  const ns = nSpec(), two = twoPhase();
  let nSp = 0, nStates = 0;
  for (let s = 1; s < 256; s++) if (cnt[s]) { nStates++; if (s <= ns) nSp += cnt[s]; }
  // межі й хорди: для двофазної структури — з копії поля після фільтра шуму
  let S = lin;
  if (two) { majorityFilter(lin, M.flt, L); S = M.flt; }
  let pairs = 0, unlike = 0;
  for (let z = 0; z < L; z++) {
    const zc = z * LL, zp = (z === L - 1 ? 0 : z + 1) * LL;
    for (let y = 0; y < L; y++) {
      const row = zc + y * L, rowY = zc + (y === L - 1 ? 0 : y + 1) * L, rowZ = zp + y * L;
      for (let x = 0; x < L; x++) {
        const s = S[row + x];
        if (s === 0) continue;                                       // пари з частинкою не рахуємо
        const sx = S[row + (x === L - 1 ? 0 : x + 1)], sy = S[rowY + x], sz = S[rowZ + x];
        if (sx !== 0) { pairs++; if (sx !== s) unlike++; }
        if (sy !== 0) { pairs++; if (sy !== s) unlike++; }
        if (sz !== 0) { pairs++; if (sz !== s) unlike++; }
      }
    }
  }
  // хорди вздовж трьох осей куба; ℓ — середня довжина хорди за всіма трьома напрямками.
  // Для двофазної структури беруться хорди фази A (вона в меншості): це розмір її доменів чи крапель.
  const only = two ? 1 : 0;
  runs.fill(0);
  for (let a = 0; a < L; a++) for (let b = 0; b < L; b++) {
    lineChords(S, (a * L + b) * L, 1, L, runs, only);                // уздовж x
    lineChords(S, a * LL + b, L, L, runs, only);                     // уздовж y
    lineChords(S, a * L + b, LL, L, runs, only);                     // уздовж z
  }
  let nCh = 0, sum = 0;
  for (let l = 1; l <= L; l++) { nCh += runs[l]; sum += runs[l] * l; }
  const ell = nCh > 0 ? sum / nCh : L;
  const B = pairs > 0 ? unlike / pairs : 0;
  // розподіл l/ℓ
  const chord = new Float32Array(HIST_BINS);
  let over = 0;
  if (nCh > 0) {
    // хорда довжини l займає на осі l/ℓ відрізок [(l − ½)/ℓ, (l + ½)/ℓ]; розкладаємо її
    // по стовпчиках пропорційно перекриттю — інакше при малих ℓ гістограма «гребінчаста»
    const k = HIST_BINS / (HIST_MAX * ell);
    let inside = 0;
    for (let l = 1; l <= L; l++) if (runs[l]) {
      const lo = (l - 0.5) * k, hi = (l + 0.5) * k;
      for (let bb = Math.floor(lo); bb <= Math.floor(hi) && bb < HIST_BINS; bb++) {
        const ov = Math.min(hi, bb + 1) - Math.max(lo, bb);
        if (ov > 0) { const w = runs[l] * ov / (hi - lo); chord[bb] += w; inside += w; }
      }
    }
    over = Math.max(0, 1 - inside / nCh);                            // частка хорд правіше краю гістограми
    const w = HIST_MAX / HIST_BINS;
    for (let b = 0; b < HIST_BINS; b++) chord[b] /= nCh * w;         // густина ймовірності
  }
  const x = state.mode === 'abnormal' ? nSp / N : state.mode === 'pinned' ? cnt[0] / N : two ? cnt[1] / N : NaN;
  const rec = { t: state.time, ell, B, x, chord, over };
  state.cur = rec; state.nStates = nStates;
  pushHist(rec);
  captureFrame(A, !!force, rec);
  updateStats();
  state.measMs = performance.now() - tm0;
}

/* Історія величин для графіків. Останній запис — завжди найсвіжіше вимірювання. Коли записів
   стає більше за HIST_CAP, лишається кожен другий, а новий запис стає постійним лише через
   подвоєний інтервал модельного часу; ближчі вимірювання тимчасові й заміщуються наступним.
   Два записи з однаковим часом не зберігаються. */
const HKEYS = ['t', 'ell', 'B', 'x', 'chord', 'over'];
function pushHist(rec) {
  const h = state.hist;
  if (state.histTail) { for (const k of HKEYS) h[k].pop(); state.histTail = false; }
  const n = h.t.length;
  if (n > 0 && rec.t <= h.t[n - 1]) return;
  for (const k of HKEYS) h[k].push(rec[k]);
  if (n > 0 && rec.t - h.t[n - 1] < state.histDt * (1 - 1e-9)) { state.histTail = true; return; }
  if (h.t.length <= HIST_CAP) return;
  const m = h.t.length, step = (h.t[m - 1] - h.t[0]) / (m - 1);
  for (const k of HKEYS) h[k] = h[k].filter((_, i) => i % 2 === 0);
  state.histDt = Math.max(2 * state.histDt, 2 * step);
  state.hover = null;
}

const fmtTime = t => (t < 100 ? t.toFixed(1) : String(Math.round(t)));
/* Величини показаного моменту: кадр історії має власні, записані разом із ним. */
function shownRec() {
  if (state.frameIdx !== null && state.frameStats[state.frameIdx]) return state.frameStats[state.frameIdx];
  return state.cur;
}
function updateStats() {
  const r = shownRec();
  if (!r) return;
  $('stat_t').textContent = fmtTime(r.t);
  $('stat_ell').innerHTML = r.ell.toFixed(2) + '<span class="small">кл</span>';
  $('stat_B').textContent = r.B.toFixed(4);
  const lab = $('stat_x_label'), val = $('stat_x');
  if (state.mode === 'abnormal') { lab.innerHTML = '<span class="sym">f</span><sub>ос</sub> особливі зерна'; val.textContent = (100 * r.x).toFixed(1) + '%'; }
  else if (state.mode === 'pinned') { lab.innerHTML = '<span class="sym">f</span> частинки'; val.textContent = (100 * r.x).toFixed(2) + '%'; }
  else if (twoPhase()) { lab.innerHTML = '<span class="sym">c</span> фаза A'; val.textContent = (100 * r.x).toFixed(2) + '%'; }
  else { lab.innerHTML = '<span class="sym">L</span>/ℓ зерен на ребро'; val.textContent = (state.L / r.ell).toFixed(1); }
}

/* ============================================================
   ІСТОРІЯ: знімки поля для повзунка часу
   ============================================================ */
function frameMax() { return Math.max(16, Math.min(400, Math.floor(FRAME_BUDGET / (geo.W * geo.H)))); }
/* Кадри зберігаються приблизно рівномірно за модельним часом, як у моделях ротаторів. Спершу кадр
   пишеться на кожному вимірюванні. Коли кадрів більше, ніж дозволяє пам'ять, лишається
   кожен другий, а інтервал між новими подвоюється. force — кадр поза сіткою (пауза, зупинка):
   тимчасовий, зникає з наступним звичайним. Разом із кадром зберігаються його величини (rec). */
function captureFrame(A, force, rec) {
  const ft = state.frameTimes, t = state.time, tail = state.frameTail ? 1 : 0, nReg = ft.length - tail;
  const offGrid = state.frameInterval > 0 && t < state.frameNext - 1e-9 * Math.max(1, t);
  if (nReg > 0) {
    if (t <= ft[nReg - 1]) return;
    if (!force && offGrid) return;
  }
  if (tail) { state.frames.pop(); ft.pop(); state.frameStats.pop(); state.frameTail = false; }
  state.frames.push(new Uint8Array(A)); ft.push(t); state.frameStats.push(rec);
  if (force && offGrid) { state.frameTail = true; return; }
  state.frameNext = t + state.frameInterval;
  if (ft.length <= frameMax()) return;
  const n = ft.length, step = (ft[n - 1] - ft[0]) / (n - 1), nf = [], nt = [], nr = [];
  for (let i = 0; i < n; i += 2) { nf.push(state.frames[i]); nt.push(ft[i]); nr.push(state.frameStats[i]); }
  state.frames = nf; state.frameTimes = nt; state.frameStats = nr;
  state.frameInterval = Math.max(2 * state.frameInterval, 2 * step);
  state.frameNext = nt[nt.length - 1] + state.frameInterval;
}
/* Індекс запису історії величин, найближчого до моменту t. */
function histIndexNear(t) {
  const ht = state.hist.t;
  if (!ht.length) return -1;
  let lo = 0, hi = ht.length - 1;
  while (hi - lo > 1) { const m = (lo + hi) >> 1; if (ht[m] <= t) lo = m; else hi = m; }
  return Math.abs(ht[lo] - t) <= Math.abs(ht[hi] - t) ? lo : hi;
}

/* ============================================================
   ВИГЛЯД КУБА
   ============================================================ */
function rotMatrix() {
  const cy = Math.cos(state.view.yaw), sy = Math.sin(state.view.yaw);
  const cp = Math.cos(state.view.pitch), sp = Math.sin(state.view.pitch);
  // спершу поворот навколо вертикальної осі y, потім нахил навколо горизонтальної x
  const Ry = [cy, 0, -sy,  0, 1, 0,  sy, 0, cy];           // стовпці
  const Rx = [1, 0, 0,  0, cp, sp,  0, -sp, cp];
  const m = new Float32Array(9);
  for (let c = 0; c < 3; c++) for (let r = 0; r < 3; r++)
    m[3 * c + r] = Rx[r] * Ry[3 * c] + Rx[3 + r] * Ry[3 * c + 1] + Rx[6 + r] * Ry[3 * c + 2];
  return m;
}
function hexToRgb01(hex) {
  const m = /^#?([0-9a-f]{6})$/i.exec((hex || '').trim());
  if (!m) return [0.96, 0.96, 0.97];
  const v = parseInt(m[1], 16);
  return [(v >> 16) / 255, ((v >> 8) & 255) / 255, (v & 255) / 255];
}
function drawView() {
  const cv = $('viewCanvas');
  const dpr = Math.min(window.devicePixelRatio || 1, 2);
  const w = Math.max(2, Math.round((cv.clientWidth || 640) * dpr)), h = Math.max(2, Math.round((cv.clientHeight || 520) * dpr));
  if (cv.width !== w || cv.height !== h) { cv.width = w; cv.height = h; }
  // що показуємо: кадр історії або поточне поле (на процесорі — з пам'яті)
  let src = null;
  if (state.frameIdx !== null && state.frames[state.frameIdx]) src = state.frames[state.frameIdx];
  else if (!onGpu()) { syncCpuField(); src = state.field; }
  if (!gpu) { drawSoft(cv, src || state.field); return; }
  if (gpu.lost) return;                                // контекст утрачено: чекаємо відновлення або заміни полотна
  const rule = state.mode === 'abnormal' ? 1 : state.mode === 'pinned' ? 2 : twoPhase() ? 3 : 0;
  const V = {
    rot: rotMatrix(),
    scale: 0.56 * Math.min(w, h) / state.L,              // куб уміщується під будь-яким кутом
    cut: state.view.cut, show: state.view.show, rule, nSpec: nSpec(),
    bg: hexToRgb01(cssv('--surface'))
  };
  if (src) gpu.uploadFrame(src);
  gpu.draw(V, !!src);
}

/* Вигляд куба без WebGL2: видимі грані малюються як зображення з афінним перетворенням
   (ортогональна проєкція квадрата — паралелограм). Є межі зерен і виріз кута; «прозорого»
   вигляду немає. Кожна комірка — 3×3 пікселі зображення, темна лінія — на боці сусіда з іншим станом. */
const softCache = {};
function drawSoft(cv, A) {
  const ctx = cv.getContext('2d');
  if (!ctx || !A) return;
  const w = cv.width, h = cv.height, L = state.L, R = rotMatrix(), pal = state.palette;
  const sc = 0.56 * Math.min(w, h) / L, K = 3;
  ctx.setTransform(1, 0, 0, 1, 0, 0);
  ctx.fillStyle = cssv('--surface') || '#f5f5f7'; ctx.fillRect(0, 0, w, h);
  ctx.imageSmoothingEnabled = false;
  const cut = state.view.cut, lim = cut > 0 ? Math.ceil(L * (1 - cut)) : L, cutOn = lim < L;
  const toCam = [R[2], R[5], R[8]];                     // напрямок на спостерігача в осях куба
  const hidden = (x, y, z) => cutOn && x >= lim && y >= lim && z >= lim;
  const lightOf = (a, sign) => {
    const nx = R[3 * a] * sign, ny = R[3 * a + 1] * sign, nz = R[3 * a + 2] * sign;
    return 0.66 + 0.34 * Math.max(0, (-0.35 * nx + 0.60 * ny + 0.72 * nz) / 1.0004);
  };
  // грань: вісь a, шар комірок cellA, площина planePos, область [u0,u1)×[v0,v1), hole — вирізана частина
  const face = (a, sign, cellA, planePos, u0, u1, v0, v1, hole, frame) => {
    const ua = (a + 1) % 3, va = (a + 2) % 3, nu = u1 - u0, nv = v1 - v0;
    if (nu <= 0 || nv <= 0) return;
    const key = nu + 'x' + nv;
    let o = softCache[key];
    if (!o) { const c = document.createElement('canvas'); c.width = nu * K; c.height = nv * K; const x = c.getContext('2d'); o = softCache[key] = { c, x, img: x.createImageData(nu * K, nv * K) }; }
    const d = o.img.data, light = lightOf(a, sign), c3 = [0, 0, 0];
    const st = (u, v) => { if (u < 0 || v < 0 || u >= L || v >= L) return -1; c3[a] = cellA; c3[ua] = u; c3[va] = v; if (hidden(c3[0], c3[1], c3[2])) return -1; return A[atlasIndex(c3[0], c3[1], c3[2])]; };
    for (let v = v0; v < v1; v++) for (let u = u0; u < u1; u++) {
      const s = (hole && u >= lim && v >= lim) ? -1 : st(u, v);
      // frame — темний контур по краю грані (ребра куба); у дна вирізу його немає
      const eu0 = s >= 0 && (u === u0 ? frame : st(u - 1, v) !== s), ev0 = s >= 0 && (v === v0 ? frame : st(u, v - 1) !== s);
      const eu1 = s >= 0 && (u === u1 - 1 || st(u + 1, v) < 0), ev1 = s >= 0 && (v === v1 - 1 || st(u, v + 1) < 0);
      const r = s >= 0 ? pal[4 * s] * light : 0, g = s >= 0 ? pal[4 * s + 1] * light : 0, b = s >= 0 ? pal[4 * s + 2] * light : 0;
      for (let j = 0; j < K; j++) for (let i = 0; i < K; i++) {
        const p = 4 * (((v - v0) * K + j) * nu * K + (u - u0) * K + i);
        if (s < 0) { d[p + 3] = 0; continue; }
        const edge = (i === 0 && eu0) || (j === 0 && ev0) || (i === K - 1 && eu1) || (j === K - 1 && ev1);
        const f = edge ? 0.45 : 1;
        d[p] = r * f; d[p + 1] = g * f; d[p + 2] = b * f; d[p + 3] = 255;
      }
    }
    o.x.putImageData(o.img, 0, 0);
    // початок зображення у координатах куба (від центра), крок на піксель уздовж u і v
    const O = [0, 0, 0]; O[a] = planePos - L / 2; O[ua] = u0 - L / 2; O[va] = v0 - L / 2;
    const px = (x, y, z) => [w / 2 + sc * (R[0] * x + R[3] * y + R[6] * z), h / 2 - sc * (R[1] * x + R[4] * y + R[7] * z)];
    const P0 = px(O[0], O[1], O[2]);
    const dux = sc * R[3 * ua] / K, duy = -sc * R[3 * ua + 1] / K, dvx = sc * R[3 * va] / K, dvy = -sc * R[3 * va + 1] / K;
    ctx.setTransform(dux, duy, dvx, dvy, P0[0], P0[1]);
    ctx.drawImage(o.c, 0, 0);
  };
  // спершу дно вирізу, потім зовнішні грані (у них на місці вирізу — отвір)
  if (cutOn) for (let a = 0; a < 3; a++) if (toCam[a] > 0) face(a, 1, lim - 1, lim, lim, L, lim, L, false, false);
  for (let a = 0; a < 3; a++) {
    const plus = toCam[a] > 0;
    face(a, plus ? 1 : -1, plus ? L - 1 : 0, plus ? L : 0, 0, L, 0, L, plus && cutOn, true);
  }
  ctx.setTransform(1, 0, 0, 1, 0, 0);
}

/* ============================================================
   ГРАФІКИ
   ============================================================ */
function beginPlot(c) {
  const dpr = window.devicePixelRatio || 1;
  const w = Math.round((c.offsetWidth || 500) * dpr), h = Math.round((c.offsetHeight || 260) * dpr);
  if (c.width !== w || c.height !== h) { c.width = w; c.height = h; }
  const ctx = c.getContext('2d');
  ctx.fillStyle = cssv('--surface') || '#f5f5f7'; ctx.fillRect(0, 0, w, h);
  const pL = 54 * dpr, pR = 18 * dpr, pT = 14 * dpr, pB = 34 * dpr;
  return { ctx, W: w, H: h, dpr, pL, pR, pT, pB, iW: w - pL - pR, iH: h - pT - pB };
}
function niceMax(v) {
  if (!(v > 0)) return 1;
  const e = Math.pow(10, Math.floor(Math.log10(v))), m = v / e;
  return (m <= 1 ? 1 : m <= 2 ? 2 : m <= 5 ? 5 : 10) * e;
}
function axes(P, o) {                 // o: xMax, yMax, xLabel, yLabel, xFmt, yFmt, xMin, yMin
  const { ctx, W, H, dpr, pL, pR, pT, pB, iW, iH } = P;
  const xMin = o.xMin || 0, yMin = o.yMin || 0;
  ctx.font = `${10 * dpr}px Inter,sans-serif`;
  for (let i = 0; i <= 4; i++) {
    const y = H - pB - iH * i / 4;
    ctx.strokeStyle = cssv('--line'); ctx.lineWidth = 0.5 * dpr;
    ctx.beginPath(); ctx.moveTo(pL, y); ctx.lineTo(W - pR, y); ctx.stroke();
    ctx.fillStyle = cssv('--text-mute'); ctx.textAlign = 'right'; ctx.textBaseline = 'middle';
    ctx.fillText(o.yFmt(yMin + (o.yMax - yMin) * i / 4), pL - 6 * dpr, y);
    const x = pL + iW * i / 4;
    ctx.textAlign = 'center'; ctx.textBaseline = 'top';
    ctx.fillText(o.xFmt(xMin + (o.xMax - xMin) * i / 4), x, H - pB + 5 * dpr);
  }
  ctx.strokeStyle = cssv('--line'); ctx.lineWidth = 1 * dpr;
  ctx.beginPath(); ctx.moveTo(pL, pT); ctx.lineTo(pL, H - pB); ctx.lineTo(W - pR, H - pB); ctx.stroke();
  ctx.fillStyle = cssv('--text-dim'); ctx.font = `${9 * dpr}px Inter,sans-serif`;
  ctx.textAlign = 'right'; ctx.textBaseline = 'bottom';
  ctx.fillText(o.xLabel, W - pR, H - 2 * dpr);
  ctx.save(); ctx.translate(12 * dpr, (H + pT - pB) / 2); ctx.rotate(-Math.PI / 2);
  ctx.textAlign = 'center'; ctx.textBaseline = 'middle'; ctx.fillText(o.yLabel, 0, 0); ctx.restore();
}
const fmtNum = v => (Math.abs(v) >= 100 ? Math.round(v).toString() : Math.abs(v) >= 10 ? v.toFixed(1) : v.toFixed(2));

/* iv. ℓ(t) і B(t) */
function markerTime() {
  if (state.hover !== null && state.hover < state.hist.t.length) return state.hist.t[state.hover];
  if (state.frameIdx !== null && state.frameTimes.length) return state.frameTimes[state.frameIdx];
  return null;
}
function timeMarker(P, tMax) {
  const t = markerTime();
  if (t === null) return;
  const { ctx, dpr, pL, pT, pB, iW, H } = P;
  const x = pL + iW * Math.min(1, t / tMax);
  ctx.save(); ctx.strokeStyle = cssv('--accent'); ctx.lineWidth = 1.5 * dpr; ctx.setLineDash([3 * dpr, 3 * dpr]); ctx.globalAlpha = 0.6;
  ctx.beginPath(); ctx.moveTo(x, pT); ctx.lineTo(x, H - pB); ctx.stroke(); ctx.restore();
}
/* Шкала з чотирьох поділок, яка вміщує [lo, hi] і має поділку на нулі, якщо lo < 0. */
function niceRange(lo, hi) {
  if (!(lo < 0)) return [0, niceMax(hi * 1.02)];
  hi = Math.max(hi, 0);
  let u = niceMax((hi - lo) / 4);
  while (Math.ceil(hi / u - 1e-9) + Math.ceil(-lo / u - 1e-9) > 4) u = niceMax(u * 1.01);
  const yMin = -Math.ceil(-lo / u - 1e-9) * u;
  return [yMin, yMin + 4 * u];
}
function drawSeries(canvasId, ys, color, yLabel, yMaxFixed) {
  const P = beginPlot($(canvasId)), h = state.hist, n = h.t.length;
  if (n < 2) return null;
  const { ctx, dpr, pL, pR, pB, iW, iH, H, W } = P;
  const tMax = Math.max(h.t[n - 1], 1e-9);
  let yMin = 0, yMax = yMaxFixed;
  if (!yMax) {
    let m = 0, lo = 0;
    for (let i = 0; i < n; i++) { if (ys[i] > m) m = ys[i]; if (ys[i] < lo) lo = ys[i]; }
    [yMin, yMax] = niceRange(lo, m);
  }
  axes(P, { xMax: tMax, yMin, yMax, xLabel: 't, MCS', yLabel, xFmt: fmtNum, yFmt: fmtNum });
  const X = t => pL + iW * (t / tMax);
  const Y = v => H - pB - iH * Math.max(0, Math.min(1, (v - yMin) / (yMax - yMin)));
  if (yMin < 0) {                                                    // нульова лінія: нижче неї — від'ємні значення
    ctx.save(); ctx.strokeStyle = cssv('--text-mute'); ctx.lineWidth = 1 * dpr;
    ctx.beginPath(); ctx.moveTo(pL, Y(0)); ctx.lineTo(W - pR, Y(0)); ctx.stroke(); ctx.restore();
  }
  ctx.strokeStyle = color; ctx.lineWidth = 1.8 * dpr; ctx.beginPath();
  for (let i = 0; i < n; i++) { const x = X(h.t[i]), y = Y(ys[i]); i === 0 ? ctx.moveTo(x, y) : ctx.lineTo(x, y); }
  ctx.stroke();
  timeMarker(P, tMax);
  return { P, X, Y };
}
/* Показник у законі росту з початковим розміром: ℓ² − ℓ₀² = K·t для зерен, ℓ³ − ℓ₀³ = K·t для двох фаз. */
const ellPow = () => (twoPhase() ? 3 : 2);
function drawEll() {
  const h = state.hist, col = cssv('--c-L') || '#8e44ad';
  if (state.ellView !== 'pow') { drawSeries('ellGraph', h.ell, col, 'ℓ, кл.'); return; }
  const p = ellPow(), l0 = h.ell.length ? Math.pow(h.ell[0], p) : 0;   // ℓ₀ — виміряна хорда при t = 0
  const G = drawSeries('ellGraph', h.ell.map(v => Math.pow(v, p) - l0), col, p === 3 ? 'ℓ³ − ℓ₀³, кл³' : 'ℓ² − ℓ₀², кл²');
  if (!G) return;
  // пряма фіту ℓ^p = C + K·t у вікні фіту: закон росту з початковим розміром дає тут пряму
  const f = fitPowerLaw();
  if (f.insufficient || !Number.isFinite(f.K)) return;
  const t1 = Math.pow(10, f.fitPoints[0][0]), t2 = Math.pow(10, f.fitPoints[f.fitPoints.length - 1][0]);
  const { ctx, dpr } = G.P;
  ctx.save(); ctx.strokeStyle = cssv('--c-S') || '#1d8348'; ctx.lineWidth = 1.6 * dpr; ctx.setLineDash([5 * dpr, 4 * dpr]);
  ctx.beginPath(); ctx.moveTo(G.X(t1), G.Y(f.C + f.K * t1 - l0)); ctx.lineTo(G.X(t2), G.Y(f.C + f.K * t2 - l0)); ctx.stroke(); ctx.restore();
}
function drawB() {
  const h = state.hist;
  const second = state.mode === 'abnormal';
  const G = drawSeries('bGraph', h.B, cssv('--c-B') || '#c2410c', second ? 'B, f' : 'B', 1);
  if (second && G) {                                                 // частка особливих зерен — другою кривою
    const { ctx, dpr } = G.P, n = h.t.length;
    ctx.strokeStyle = cssv('--c-E') || '#1d1d1f'; ctx.lineWidth = 1.8 * dpr; ctx.beginPath();
    for (let i = 0; i < n; i++) { const x = G.X(h.t[i]), y = G.Y(h.x[i]); i === 0 ? ctx.moveTo(x, y) : ctx.lineTo(x, y); }
    ctx.stroke();
  }
}

/* v. розподіл хорд */
function drawChord() {
  const P = beginPlot($('chordGraph')), h = state.hist, rec = shownRec();
  if (!rec) return;
  const { ctx, dpr, pL, pB, iW, iH, H } = P;
  const now = rec.chord;
  // розподіл у момент, близький до t/4, — для порівняння форми; його справжній час — у легенді
  let old = null, tOld = 0;
  if (rec.t > 4 && h.t.length > 1) {
    const j = histIndexNear(rec.t / 4);
    if (j >= 0 && h.t[j] > 0 && h.t[j] < 0.6 * rec.t) { old = h.chord[j]; tOld = h.t[j]; }
  }
  $('chordOldName').textContent = old ? 't = ' + fmtTime(tOld) : 't/4';
  $('chordOver').textContent = 'понад 4: ' + (100 * rec.over).toFixed(1) + ' %';
  let m = 0; for (let b = 0; b < HIST_BINS; b++) { if (now[b] > m) m = now[b]; if (old && old[b] > m) m = old[b]; }
  const yMax = niceMax(m * 1.05);
  axes(P, { xMax: HIST_MAX, yMax, xLabel: 'l / ℓ', yLabel: 'густина ймовірності', xFmt: v => v.toFixed(0), yFmt: fmtNum });
  const bw = iW / HIST_BINS;
  ctx.fillStyle = cssv('--c-L') || '#8e44ad'; ctx.globalAlpha = 0.55;
  for (let b = 0; b < HIST_BINS; b++) { const hgt = iH * Math.min(1, now[b] / yMax); ctx.fillRect(pL + b * bw + 1 * dpr, H - pB - hgt, bw - 2 * dpr, hgt); }
  ctx.globalAlpha = 1;
  if (old) {
    ctx.strokeStyle = cssv('--text-dim') || '#86868b'; ctx.lineWidth = 1.6 * dpr; ctx.beginPath();
    for (let b = 0; b < HIST_BINS; b++) { const x = pL + (b + 0.5) * bw, y = H - pB - iH * Math.min(1, old[b] / yMax); b === 0 ? ctx.moveTo(x, y) : ctx.lineTo(x, y); }
    ctx.stroke();
  }
}

/* vi. кінетика: фіт ℓ = A·t^n і фіт ℓ^p = C + K·t у тому самому вікні */
/* Очікуваний показник є лише там, де для нього є теорія: 1/2 для нормального росту зерен,
   1/3 для двофазної структури. Для аномального росту і росту з частинками його немає. */
function refExp() {
  if (twoPhase()) return 1 / 3;
  if (state.mode === 'abnormal' || (state.mode === 'pinned' && state.fp > 0)) return null;
  return 0.5;
}
function fitPowerLaw() {
  const h = state.hist, T_MIN = 10, hi = state.L / 4, p = ellPow();
  const all = [], fit = [];
  for (let i = 0; i < h.t.length; i++) if (h.t[i] > 0) {
    const q = [Math.log10(h.t[i]), Math.log10(h.ell[i]), h.t[i], h.ell[i]];
    all.push(q);
    if (h.t[i] >= T_MIN && h.ell[i] <= hi) fit.push(q);
  }
  if (fit.length < 8) return { points: all, fitPoints: fit, insufficient: true, tMin: T_MIN };
  let sx = 0, sy = 0, sxx = 0, sxy = 0; const n = fit.length;
  for (const [x, y] of fit) { sx += x; sy += y; sxx += x * x; sxy += x * y; }
  const den = n * sxx - sx * sx;
  if (Math.abs(den) < 1e-12) return { points: all, fitPoints: fit, insufficient: true, tMin: T_MIN };
  const slope = (n * sxy - sx * sy) / den, icpt = (sy - slope * sx) / n, mx = sx / n, my = sy / n;
  let ssR = 0, ssT = 0, sxc = 0;
  for (const [x, y] of fit) { const e = y - (slope * x + icpt); ssR += e * e; ssT += (y - my) * (y - my); sxc += (x - mx) * (x - mx); }
  // закон із початковим розміром: ℓ^p = C + K·t — лінійна регресія ℓ^p від t
  let qx = 0, qy = 0, qxx = 0, qxy = 0, qyy = 0;
  for (const q of fit) { const t = q[2], v = Math.pow(q[3], p); qx += t; qy += v; qxx += t * t; qxy += t * v; qyy += v * v; }
  const qden = n * qxx - qx * qx;
  const K = Math.abs(qden) > 1e-12 ? (n * qxy - qx * qy) / qden : NaN;
  const qTot = qyy - qy * qy / n;
  const r2p = (qTot > 1e-12 && Number.isFinite(K)) ? Math.max(0, K * (qxy - qx * qy / n) / qTot) : NaN;
  return { n: slope, err: sxc > 1e-12 ? 1.96 * Math.sqrt(ssR / Math.max(1, n - 2) / sxc) : 0, A: Math.pow(10, icpt),
    r2: ssT > 1e-12 ? 1 - ssR / ssT : 0, K, C: Number.isFinite(K) ? (qy - K * qx) / n : NaN, r2p,
    count: n, points: all, fitPoints: fit, tMin: T_MIN };
}
function drawKin() {
  const P = beginPlot($('kinGraph')), f = fitPowerLaw(), pts = f.points;
  const st = $('kin_status'), ref = refExp(), two = twoPhase(), refTxt = two ? 't^(1/3)' : 't^(1/2)';
  const sup = ellPow() === 3 ? '³' : '²';
  $('kin_ref').textContent = ref === null ? '—' : (two ? '1/3' : '1/2');
  $('kin_K_key').textContent = 'K у ℓ' + sup + ' = C + K·t';
  $('kin_C_key').textContent = 'C, кл' + sup;
  $('kin_r2p_key').textContent = 'R² для ℓ' + sup;
  const setStatus = (text, cls) => { st.textContent = text; st.className = 'kin-fit-status' + (cls ? ' ' + cls : ''); };
  if (!f.insufficient) {
    $('kin_n').textContent = f.n.toFixed(3) + ' ± ' + f.err.toFixed(3);
    $('kin_A').textContent = f.A.toFixed(3); $('kin_r2').textContent = f.r2.toFixed(4);
    $('kin_K').textContent = Number.isFinite(f.K) ? f.K.toPrecision(3) : '—';
    $('kin_C').textContent = Number.isFinite(f.C) ? f.C.toPrecision(3) : '—';
    $('kin_r2p').textContent = Number.isFinite(f.r2p) ? f.r2p.toFixed(4) : '—';
    $('kin_pts').textContent = f.count + ' / ' + pts.length;
    // оцінка одного прогону: без висновків, сильніших за те, що видно з одного фіту
    if (state.mode === 'abnormal') setStatus('аномальний ріст: степеневого закону для ℓ не очікується');
    else if (ref === null) setStatus('ріст із частинками: показник не має очікуваного значення');
    else {
      const dn = f.n - ref;
      if (Math.abs(dn) <= 0.05) setStatus('у цьому прогоні узгоджується з ' + refTxt, 'ok');
      else if (two) { if (dn < 0) setStatus('менше за 1/3: на таких часах це звичайно'); else setStatus('більше за 1/3 у цьому вікні', 'warn'); }
      else if (dn < -0.12) setStatus('помітно менше за 1/2', 'warn');
      else if (dn < 0) setStatus('дещо менше за 1/2: ще помітний початковий розмір');
      else setStatus('більше за 1/2 у цьому вікні', 'warn');
    }
  } else {
    for (const id of ['kin_n', 'kin_A', 'kin_r2', 'kin_K', 'kin_C', 'kin_r2p']) $(id).textContent = '—';
    $('kin_pts').textContent = '0 / ' + pts.length;
    setStatus('мало точок у вікні фіту (потрібно ≥ 8)');
  }
  if (pts.length < 2) return;
  const { ctx, W, H, dpr, pL, pR, pT, pB, iW, iH } = P;
  let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity;
  for (const [x, y] of pts) { if (x < x0) x0 = x; if (x > x1) x1 = x; if (y < y0) y0 = y; if (y > y1) y1 = y; }
  const xp = (x1 - x0) * 0.04 + 0.05, yp = (y1 - y0) * 0.08 + 0.05;
  x0 -= xp; x1 += xp; y0 -= yp; y1 += yp;
  axes(P, { xMin: x0, xMax: x1, yMin: y0, yMax: y1, xLabel: 'log t', yLabel: 'log ℓ', xFmt: v => v.toFixed(1), yFmt: v => v.toFixed(2) });
  const X = x => pL + iW * (x - x0) / (x1 - x0), Y = y => H - pB - iH * (y - y0) / (y1 - y0);
  const inFit = new Set(f.fitPoints);
  ctx.fillStyle = cssv('--text-dim'); ctx.globalAlpha = 0.5;
  for (const p of pts) if (!inFit.has(p)) { ctx.beginPath(); ctx.arc(X(p[0]), Y(p[1]), 1.5 * dpr, 0, 6.2832); ctx.fill(); }
  ctx.globalAlpha = 1; ctx.fillStyle = cssv('--c-L') || '#8e44ad';
  for (const p of f.fitPoints) { ctx.beginPath(); ctx.arc(X(p[0]), Y(p[1]), 1.9 * dpr, 0, 6.2832); ctx.fill(); }
  if (!f.insufficient) {
    const a = f.fitPoints[0][0], b = f.fitPoints[f.fitPoints.length - 1][0], li = Math.log10(f.A);
    ctx.save(); ctx.strokeStyle = cssv('--c-S') || '#1d8348'; ctx.lineWidth = 1.8 * dpr; ctx.setLineDash([5 * dpr, 4 * dpr]);
    ctx.beginPath(); ctx.moveTo(X(a), Y(li + f.n * a)); ctx.lineTo(X(b), Y(li + f.n * b)); ctx.stroke(); ctx.restore();
    if (ref !== null) {                                              // нахил для порівняння — через середину фіту
      const mx = (a + b) / 2, my = li + f.n * mx;
      ctx.save(); ctx.beginPath(); ctx.rect(pL, pT, iW, iH); ctx.clip();
      ctx.strokeStyle = cssv('--text-dim'); ctx.lineWidth = 1 * dpr; ctx.setLineDash([2 * dpr, 4 * dpr]); ctx.globalAlpha = 0.6;
      ctx.beginPath(); ctx.moveTo(X(x0), Y(my + ref * (x0 - mx))); ctx.lineTo(X(x1), Y(my + ref * (x1 - mx))); ctx.stroke(); ctx.restore();
    }
  }
}

function redrawPlots() { drawEll(); drawB(); drawChord(); drawKin(); }
function redrawAll() { drawView(); redrawPlots(); updateStats(); state.needsRedraw = false; }

/* ============================================================
   ДОКУМЕНТАЦІЯ
   ============================================================ */
let docsRendered = false;
let katexTries = 0;
function renderDocsFormulas() {
  if (docsRendered) return;
  // Якщо KaTeX (CDN) не завантажився — кілька разів чекаємо, потім лишаємо
  // текстовий fallback всередині .formula-block (працює офлайн / без CDN).
  if (typeof katex === 'undefined') {
    if (katexTries++ < 15) { setTimeout(renderDocsFormulas, 200); }
    return;
  }
  document.querySelectorAll('.docs-content .formula-block[data-tex]').forEach(el => {
    try { katex.render(el.getAttribute('data-tex'), el, {throwOnError:false, displayMode:true}); } catch(_){}
  });
  document.querySelectorAll('.docs-content .formula-inline[data-tex]').forEach(el => {
    try { katex.render(el.getAttribute('data-tex'), el, {throwOnError:false, displayMode:false}); } catch(_){}
  });
  docsRendered = true;
}

function switchPage(pageId) {
  document.querySelectorAll('.top-nav button[data-page]').forEach(b =>
    b.classList.toggle('active', b.dataset.page === pageId)
  );
  document.querySelectorAll('.page').forEach(p =>
    p.classList.toggle('active', p.id === 'page-' + pageId)
  );
  if (pageId === 'docs') {
    renderDocsFormulas();
    window.scrollTo({top:0, behavior:'instant'});
  }
}

function setupDocsToc() {
  const sections = Array.from(document.querySelectorAll('.docs-content section[id]'));
  const links    = Array.from(document.querySelectorAll('#docsTocList a'));
  if (!sections.length) return;
  function onScroll() {
    if (!$('page-docs').classList.contains('active')) return;
    const sy = window.scrollY + 90;
    let active = sections[0].id;
    for (const s of sections) if (s.offsetTop <= sy) active = s.id;
    links.forEach(a => a.classList.toggle('active', a.getAttribute('href') === '#'+active));
  }
  window.addEventListener('scroll', onScroll, {passive:true});
  links.forEach(a => a.addEventListener('click', e => {
    e.preventDefault();
    const t = document.querySelector(a.getAttribute('href'));
    if (t) t.scrollIntoView({behavior:'smooth', block:'start'});
  }));
  onScroll();
}


/* ============================================================
   КЕРУВАННЯ
   ============================================================ */
let scenDropdown, modeDropdown, neighDropdown;

function toCustom() {
  if (state.scen !== 'custom') { state.scen = 'custom'; if (scenDropdown) scenDropdown.setValue('custom'); }
}
function applyScenario(v) {
  const sc = SCENARIOS.find(o => o.value === v);
  state.scen = v;
  if (sc && sc.p) for (const k in sc.p) state[k] = sc.p[k];
  state.view.show = 0;
  syncControls(); doReset();
}
/* Типові значення при ручній зміні типу досліду. */
function applyModeDefaults() {
  if (twoPhase()) { state.T = 1.35; if (state.L > 96) state.L = 64; }
  else { if (state.T > 2) state.T = 1.0; }
  state.view.show = 0;
}
/* Аномальний ріст потребує і особливих, і звичайних орієнтацій: Q не менше чотирьох. */
function clampQ(anchor) {
  if (state.mode !== 'abnormal' || state.Q >= Q_MIN_ABN) return;
  state.Q = Q_MIN_ABN;
  if (window.labToast && anchor) labToast(anchor, 'Для аномального росту потрібно щонайменше ' + Q_MIN_ABN + ' орієнтації: Q = ' + Q_MIN_ABN, 3500);
}
function mountDropdowns() {
  scenDropdown = buildCustomDropdown({ options: SCENARIOS, value: state.scen,
    onChange: v => { if (v !== 'custom') applyScenario(v); else state.scen = 'custom'; } });
  $('scenMount').appendChild(scenDropdown.element);
  modeDropdown = buildCustomDropdown({ options: MODE_OPTIONS, value: state.mode,
    onChange: v => { state.mode = v; toCustom(); applyModeDefaults(); clampQ($('Q_slider')); syncControls(); doReset(); } });
  $('modeMount').appendChild(modeDropdown.element);
  neighDropdown = buildCustomDropdown({ options: NEIGH_OPTIONS, value: String(state.Z),
    onChange: v => { state.Z = +v; toCustom(); syncControls(); doReset(); } });
  $('neighMount').appendChild(neighDropdown.element);
}

function updateBackendBadge() {
  const el = $('backendBadge');
  if (!el) return;
  // напис короткий і сталої ширини; подробиці й результат заміру — у підказці
  el.className = 'backend-badge ' + (onGpu() ? 'gpu' : 'cpu');
  el.textContent = onGpu() ? 'відеокарта (WebGL2)' : 'процесор';
  let tip = onGpu() ? 'Кроки Монте-Карло виконує відеокарта'
    : (gpu ? 'Кроки Монте-Карло виконує процесор; куб малює відеокарта' : 'Відеокарта недоступна (немає WebGL2 або вона відмовила): рахує і малює процесор');
  if (state.backend === 'auto' && state.bench && gpuReady())
    tip += `. Замір одного MCS на початковому полі: відеокарта ${state.bench.gpuMs.toFixed(1)} мс, процесор ${state.bench.cpuMs.toFixed(1)} мс`;
  el.title = tip;
  document.querySelectorAll('#backendToggle button').forEach(b => b.classList.toggle('active', b.dataset.backend === state.backend));
}
function updateStatusPill() {
  $('statusPill').classList.toggle('running', state.running);
  $('statusLabel').textContent = state.running ? 'RUN' : 'PAUSE';
}

/* Після «Старт» фізичні параметри і списки заблоковані; розблоковує їх лише «Скинути».
   Швидкість часу, обертання, виріз і перемикач вигляду доступні завжди. */
const LOCKABLE = ['L', 'Q', 'T', 'mu', 'fp', 'c'];
const LOCK_REASON = 'Змінюється лише до старту. Натисніть «Скинути».';
const NA_REASON = {
  Q: 'У двофазній структурі станів два.',
  mu: 'Діє лише для типу «Аномальний ріст».',
  fp: 'Діє лише для типу «Ріст зерен із частинками».',
  c: 'Діє лише для типу «Двофазна структура».'
};
function notApplicable(k) {
  if (k === 'Q') return twoPhase();
  if (k === 'mu') return state.mode !== 'abnormal';
  if (k === 'fp') return state.mode !== 'pinned';
  if (k === 'c') return !twoPhase();
  return false;
}
function setParamsLocked(locked) { state.paramsLocked = locked; syncControls(); }

function fmtT() {
  let s = state.T.toFixed(2);
  if (twoPhase()) s += ' · T/T꜀ = ' + (state.T / TC_TWO).toFixed(2);
  return s;
}
const SHOW_LABEL = { grain: 'частина зерен', abnormal: 'особливі зерна', pinned: 'частинки', two: 'фаза A' };
function syncControls() {
  $('L_slider').value = state.L;   $('L_val').textContent = state.L;
  $('Q_slider').value = state.Q;   $('Q_val').textContent = twoPhase() ? 2 : state.Q;
  $('T_slider').value = state.T;   $('T_val').textContent = fmtT();
  $('mu_slider').value = state.mu; $('mu_val').textContent = state.mu.toFixed(2);
  $('fp_slider').value = state.fp; $('fp_val').textContent = state.fp + ' %';
  $('c_slider').value = state.c;   $('c_val').textContent = state.c + ' %';
  $('speed_slider').value = state.speedIdx; $('speed_val').textContent = SPEEDS[state.speedIdx] + '×';
  $('cut_slider').value = Math.round(state.view.cut * 100); $('cut_val').textContent = Math.round(state.view.cut * 100) + ' %';
  if (scenDropdown) scenDropdown.setValue(state.scen);
  if (modeDropdown) modeDropdown.setValue(state.mode);
  if (neighDropdown) neighDropdown.setValue(String(zEff()));

  const locked = state.paramsLocked;
  for (const k of LOCKABLE) {
    const sl = $(k + '_slider'), blk = $('blk_' + k), na = notApplicable(k);
    sl.disabled = locked || na;
    blk.classList.toggle('is-locked', locked || na);
    blk.title = locked ? LOCK_REASON : (na ? NA_REASON[k] : '');
  }
  document.querySelectorAll('#backendToggle button').forEach(b => { b.disabled = locked; b.title = locked ? LOCK_REASON : ''; });
  for (const d of [scenDropdown, modeDropdown]) if (d) { d.setDisabled(locked); d.element.title = locked ? LOCK_REASON : ''; }
  if (neighDropdown) {
    const fixed = twoPhase();
    neighDropdown.setDisabled(locked || fixed);
    neighDropdown.element.title = locked ? LOCK_REASON : (fixed ? 'Двофазна структура рахується з 6 сусідами.' : '');
  }
  $('legendSpecial').hidden = state.mode !== 'abnormal';
  document.querySelectorAll('#ellToggle button').forEach(b => {
    b.classList.toggle('active', b.dataset.ev === state.ellView);
    if (b.dataset.ev === 'pow') b.textContent = twoPhase() ? 'ℓ³ − ℓ₀³' : 'ℓ² − ℓ₀²';
  });
  document.querySelectorAll('#showToggle button').forEach(b => {
    b.classList.toggle('active', +b.dataset.show === state.view.show);
    if (b.dataset.show === '1') b.textContent = 'Прозорий · ' + SHOW_LABEL[state.mode];
  });
}

function showDone() {
  const el = $('doneStrip');
  el.innerHTML = '<span class="done-text"><b>Лишилося одне зерно.</b> Одна орієнтація зайняла весь куб. Щоб почати новий дослід, натисніть «Скинути».</span>' + '<button type="button" class="done-close" aria-label="Сховати повідомлення" title="Сховати">×</button>';
  el.hidden = false;
}
function hideDone() { const el = $('doneStrip'); if (el) el.hidden = true; }

/* ============================================================
   ПОВЗУНОК ЧАСУ
   ============================================================ */
let scrubbing = false;
function updateScrubberUI() {
  const fill = $('scrubberFill'), thumb = $('scrubberThumb'), tm = $('scrubberTime'), back = $('scrubberBackBtn');
  if (state.frameIdx !== null && state.frameTimes.length) {
    const t = state.frameTimes[state.frameIdx], pct = state.time > 0 ? 100 * t / state.time : 0;
    fill.style.width = pct + '%'; thumb.style.left = pct + '%';
    tm.textContent = 't = ' + (t < 100 ? t.toFixed(1) : Math.round(t)) + ' MCS';
    back.hidden = false;
  } else {
    const pct = state.time > 0 ? 100 : 0;
    fill.style.width = pct + '%'; thumb.style.left = pct + '%';
    tm.innerHTML = '<span class="live">live</span>';
    back.hidden = true;
  }
}
function scrubTo(clientX) {
  const r = $('scrubberTrack').getBoundingClientRect(), ft = state.frameTimes;
  if (ft.length < 2) return;
  const tt = Math.max(0, Math.min(1, (clientX - r.left) / r.width)) * state.time;
  let best = 0;
  for (let i = 1; i < ft.length; i++) if (Math.abs(ft[i] - tt) < Math.abs(ft[best] - tt)) best = i;
  state.frameIdx = best;
  updateScrubberUI(); state.needsRedraw = true;
}
function exitScrub() { state.frameIdx = null; updateScrubberUI(); state.needsRedraw = true; }

/* ============================================================
   ГОЛОВНИЙ ЦИКЛ
   ============================================================ */
let tPrev = 0, tLastMeasure = 0;
function loop(ts) {
  requestAnimationFrame(loop);
  const now = ts || performance.now();
  const frameMs = tPrev ? now - tPrev : 16; tPrev = now;
  if (state.running && state.frameIdx === null) {
    // саморегулювання: виклики до відеокарти асинхронні, тому дивимось на тривалість кадру
    const want = SPEEDS[state.speedIdx] * passesPerMCS() / 2;          // 1× = 1 MCS на кадр при 30 кадр/с
    if (frameMs > 60) state.budget = Math.max(1, state.budget * 0.6);
    else if (frameMs < 28) state.budget = Math.min(want, state.budget * 1.25 + 1);
    state.passAcc += Math.min(want, state.budget);
    const n = Math.floor(state.passAcc); state.passAcc -= n;
    if (onGpu()) { if (n > 0) advance(n); }
    else {                                   // процесор рахує синхронно: не довше ~22 мс на кадр
      const t0 = performance.now();
      for (let k = 0; k < n && performance.now() - t0 < 22; k++) advance(1);
    }
    if (now - tLastMeasure > Math.max(300, 4 * state.measMs)) {
      measure(); tLastMeasure = now;
      // кінець досліду — коли в кубі лишилась одна орієнтація (для двох фаз зі сталим складом такого не буває)
      if (!twoPhase() && state.nStates <= 1) { captureFrame(state.field, true, state.cur); state.running = false; state.stopReason = 'one'; updateStatusPill(); showDone(); }
      updateScrubberUI(); redrawPlots();
    }
    drawView();
  } else if (state.needsRedraw) redrawAll();
}

/* ============================================================
   ЕКСПОРТ
   ============================================================ */
function download(href, name) { const a = document.createElement('a'); a.download = name; a.href = href; a.click(); }
function exportCSV() {
  const h = state.hist;
  const xName = state.mode === 'abnormal' ? 'f_special' : state.mode === 'pinned' ? 'f_particles' : twoPhase() ? 'c_A' : '';
  let out = `# model 1.6 Potts 3D (checkerboard Monte Carlo, backend=${onGpu() ? 'webgl2' : 'cpu'}): type=${state.mode}, neighbors=${zEff()}, L=${state.L}, Q=${qEff()}, T=${state.T} (J/kB)` +
    (state.mode === 'abnormal' ? `, mu=${state.mu}, special_states=${nSpec()}` : '') +
    (state.mode === 'pinned' ? `, particles=${state.fp}% (3x3x3 cubes)` : '') +
    (twoPhase() ? `, c=${state.c}% (Kawasaki exchange)` : '') +
    (twoPhase() ? ', ell and B after majority noise filter (site + 6 nearest neighbours)' : '') +
    `, time in MCS, ell = mean chord ${twoPhase() ? 'of phase A ' : ''}along x, y, z in cells, B = fraction of unlike nearest-neighbour pairs\n`;
  out += 't,ell,B' + (xName ? ',' + xName : '') + '\n';
  for (let i = 0; i < h.t.length; i++) out += [h.t[i], h.ell[i], h.B[i]].concat(xName ? [h.x[i]] : []).map(v => (+v).toPrecision(6)).join(',') + '\n';
  const url = URL.createObjectURL(new Blob([out], { type: 'text/csv' }));
  download(url, `potts3d_${state.mode}_L${state.L}.csv`); setTimeout(() => URL.revokeObjectURL(url), 1000);
}
function exportViewPNG() {
  drawView();                                             // малюємо й одразу копіюємо: буфер WebGL не зберігається
  const cv = $('viewCanvas'), tmp = document.createElement('canvas');
  tmp.width = cv.width; tmp.height = cv.height;
  tmp.getContext('2d').drawImage(cv, 0, 0);
  const t = state.frameIdx !== null && state.frameTimes.length ? state.frameTimes[state.frameIdx] : state.time;   // час показаного кадру
  download(window.labCropPNG ? labCropPNG(tmp) : tmp.toDataURL(), `potts3d_${state.mode}_t${Math.round(t)}.png`);
}
function exportPlotPNG(id, name) {
  download(window.labExportShot ? labExportShot($(id), redrawPlots) : $(id).toDataURL(), name);
}

/* ============================================================
   ПОЛОТНО КУБА І ВІДМОВИ ВІДЕОКАРТИ
   ============================================================ */
function bindCanvas(cv) {
  let drag = null;
  cv.addEventListener('pointerdown', e => { drag = { x: e.clientX, y: e.clientY, yaw: state.view.yaw, pitch: state.view.pitch }; cv.setPointerCapture(e.pointerId); cv.classList.add('dragging'); });
  cv.addEventListener('pointermove', e => {
    if (!drag) return;
    state.view.yaw = drag.yaw + (e.clientX - drag.x) * 0.008;
    state.view.pitch = Math.max(-1.45, Math.min(1.45, drag.pitch + (e.clientY - drag.y) * 0.008));
    state.needsRedraw = true;
  });
  const endDrag = () => { drag = null; cv.classList.remove('dragging'); };
  cv.addEventListener('pointerup', endDrag); cv.addEventListener('pointercancel', endDrag);
  cv.addEventListener('webglcontextlost', e => { e.preventDefault(); onGpuLost(); });
  cv.addEventListener('webglcontextrestored', onGpuRestored);
}
/* Полотно, на якому вже створено контекст WebGL, не може дати контекст 2D. Тому, коли
   відеокарта відмовила (шейдер не зібрався, текстури не створились, контекст не відновився),
   полотно замінюється чистим — на ньому куб малює процесор. */
function dropGpu() {
  gpu = null;
  const old = $('viewCanvas'), cv = old.cloneNode(false);
  cv.classList.remove('dragging');
  old.replaceWith(cv); bindCanvas(cv);
  for (const k in softCache) delete softCache[k];
  if (state.view.show === 1) state.view.show = 0;
  state.bench = null;
  state.needsRedraw = true;
}
function gpuFailed(err, text) {
  if (window.console) console.error('model 1.6:', err);
  dropGpu();
  if (window.labToast) labToast($('backendToggle'), text, 4500);
}
/* Якщо рахувала відеокарта, поле на ній утрачено: продовжуємо на процесорі з останнього зчитаного стану. */
function takeOverOnCpu() {
  if (!onGpu()) return;
  if (cpu.L !== state.L) cpu.resize(state.L);
  cpu.fromAtlas(state.field); cpu.seed((state.key ^ Math.imul(gpu ? gpu.passCount + 1 : 1, 0x9e3779b1)) | 0); cpuDirty = false;
  if (state.cur) state.time = state.cur.t;             // state.field відповідає останньому вимірюванню
  state.active = 'cpu';
}
let lostTimer = 0;
function onGpuLost() {
  if (!gpu || gpu.lost) return;
  gpu.lost = true;
  takeOverOnCpu();
  updateBackendBadge();
  if (window.labToast) labToast($('backendToggle'), 'Браузер скинув контекст WebGL — далі рахує процесор', 4500);
  clearTimeout(lostTimer);
  lostTimer = setTimeout(() => { if (gpu && gpu.lost) { dropGpu(); syncControls(); updateBackendBadge(); } }, 1500);
  state.needsRedraw = true;
}
function onGpuRestored() {
  if (!gpu) return;
  clearTimeout(lostTimer);
  try { gpu.rebuild(state.L); gpu.setPalette(state.palette); }
  catch (e) { if (window.console) console.error('model 1.6:', e); dropGpu(); syncControls(); }
  updateBackendBadge();
  state.needsRedraw = true;
}

/* ============================================================
   ПРИВ'ЯЗКА ІНТЕРФЕЙСУ
   ============================================================ */
function bindUI() {
  document.querySelectorAll('.top-nav button[data-page]').forEach(b =>
    b.addEventListener('click', () => switchPage(b.dataset.page)));

  $('startBtn').addEventListener('click', () => {
    if (state.stopReason) { if (window.labToast) labToast($('startBtn'), 'Дослід завершено — натисніть «Скинути»'); return; }
    if (state.frameIdx !== null) exitScrub();
    state.running = true; setParamsLocked(true); updateStatusPill();
  });
  $('pauseBtn').addEventListener('click', () => {
    if (state.running) { measure(false, true); redrawPlots(); }
    state.running = false; state.needsRedraw = true; updateStatusPill(); updateScrubberUI();
  });
  $('resetBtn').addEventListener('click', () => { setParamsLocked(false); doReset(); });
  $('csvBtn').addEventListener('click', exportCSV);
  document.querySelectorAll('#backendToggle button').forEach(b => b.addEventListener('click', () => {
    if (state.paramsLocked) return;
    state.backend = b.dataset.backend;
    if (state.backend === 'gpu' && !gpuReady() && window.labToast) labToast(b, 'WebGL2 недоступний у цьому браузері — рахує процесор', 3500);
    doReset();
  }));
  $('doneStrip').addEventListener('click', e => { if (e.target.closest('.done-close')) hideDone(); });

  // фізичні параметри: зміна починає дослід заново
  const P = [['L', v => v], ['Q', v => v], ['T', v => (+v).toFixed(2)], ['mu', v => (+v).toFixed(2)], ['fp', v => v + ' %'], ['c', v => v + ' %']];
  P.forEach(([k, fmt]) => {
    const sl = $(k + '_slider');
    sl.addEventListener('input', () => { $(k + '_val').textContent = fmt(sl.value); });
    sl.addEventListener('change', () => {
      if (state.paramsLocked) return;
      state[k] = +sl.value; if (k === 'Q') clampQ(sl); toCustom(); syncControls(); doReset();
      if (k === 'L' && state.L >= 128 && window.labToast) labToast(sl, 'Куб ' + state.L + '³ — понад два мільйони комірок: на слабкій відеокарті рахунок буде повільним', 4000);
    });
  });
  $('speed_slider').addEventListener('input', () => { state.speedIdx = +$('speed_slider').value; $('speed_val').textContent = SPEEDS[state.speedIdx] + '×'; });

  // вигляд
  $('cut_slider').addEventListener('input', () => { state.view.cut = +$('cut_slider').value / 100; $('cut_val').textContent = $('cut_slider').value + ' %'; state.needsRedraw = true; });
  document.querySelectorAll('#showToggle button').forEach(b => b.addEventListener('click', () => {
    if (b.dataset.show === '1' && !gpuReady()) { if (window.labToast) labToast(b, 'Прозорий вигляд потребує WebGL2'); return; }
    if (b.dataset.show === '1' && state.mode === 'pinned' && state.fp === 0) { if (window.labToast) labToast(b, 'Частинок немає: f = 0'); return; }
    state.view.show = +b.dataset.show; syncControls(); state.needsRedraw = true;
  }));
  $('viewResetBtn').addEventListener('click', () => { state.view.yaw = -0.62; state.view.pitch = 0.48; state.needsRedraw = true; });
  bindCanvas($('viewCanvas'));
  document.querySelectorAll('#ellToggle button').forEach(b => b.addEventListener('click', () => {
    state.ellView = b.dataset.ev; syncControls(); drawEll();
  }));

  // повзунок часу
  const track = $('scrubberTrack');
  track.addEventListener('pointerdown', e => {
    if (state.frameTimes.length < 2) return;
    e.preventDefault(); scrubbing = true;
    if (state.running) { measure(false, true); state.running = false; updateStatusPill(); }
    track.setPointerCapture(e.pointerId); scrubTo(e.clientX);
  });
  track.addEventListener('pointermove', e => { if (scrubbing) scrubTo(e.clientX); });
  const endScrub = () => { scrubbing = false; };
  track.addEventListener('pointerup', endScrub); track.addEventListener('pointercancel', endScrub);
  $('scrubberBackBtn').addEventListener('click', exitScrub);

  // маркер часу на графіках ℓ(t) і B(t)
  ['ellGraph', 'bGraph'].forEach(id => {
    const c = $(id);
    c.addEventListener('mousemove', e => {
      const h = state.hist, n = h.t.length; if (n < 2) return;
      const r = c.getBoundingClientRect(), dpr = window.devicePixelRatio || 1;
      const fx = ((e.clientX - r.left) / r.width * c.width - 54 * dpr) / (c.width - 72 * dpr);
      if (fx < 0 || fx > 1) { if (state.hover !== null) { state.hover = null; drawEll(); drawB(); } return; }
      const tt = fx * h.t[n - 1]; let best = 0;
      for (let i = 1; i < n; i++) if (Math.abs(h.t[i] - tt) < Math.abs(h.t[best] - tt)) best = i;
      if (best !== state.hover) { state.hover = best; drawEll(); drawB(); }
    });
    c.addEventListener('mouseleave', () => { if (state.hover !== null) { state.hover = null; drawEll(); drawB(); } });
  });

  $('pngViewBtn').addEventListener('click', exportViewPNG);
  $('pngEllBtn').addEventListener('click', () => exportPlotPNG('ellGraph', 'potts3d_ell.png'));
  $('pngBBtn').addEventListener('click', () => exportPlotPNG('bGraph', 'potts3d_B.png'));
  $('pngChordBtn').addEventListener('click', () => exportPlotPNG('chordGraph', 'potts3d_chords.png'));
  $('pngKinBtn').addEventListener('click', () => exportPlotPNG('kinGraph', 'potts3d_kinetics.png'));

  attachInfoTooltips();
  window.addEventListener('resize', () => { state.needsRedraw = true; });
}

/* ============================================================
   СТАРТ
   ============================================================ */
function initGpu() {
  if (!Potts3DGpu.available()) return false;
  try { gpu = new Potts3DGpu($('viewCanvas')); return true; }
  catch (e) {
    // контекст на полотні вже створено, але шейдери не зібралися: далі рахує і малює процесор
    if (window.console) console.error('model 1.6:', e);
    dropGpu(); return false;
  }
}
bindUI();
mountDropdowns();
initGpu();                         // без WebGL2 модель рахує і малює на процесорі
applyScenario(state.scen);
setupDocsToc();
requestAnimationFrame(loop);
