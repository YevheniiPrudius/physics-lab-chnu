'use strict';

/* ============================================================
   ВИПАДНІ СПИСКИ — дані
   ============================================================ */
const SCENARIOS = [
  { value: 'gg-random', label: 'Ріст зерен · з випадкового поля',
    description: 'Кожна комірка стартує з випадковою орієнтацією. За кілька MCS хаос збирається в дрібні зерна, далі межі рухаються до своїх центрів кривини, малі зерна зникають, а середній розмір росте як t^(1/2).',
    p: { mode: 'neighbor', neighborhood: 4, init: 'random', q: 16, T: 0.35, L: 96 } },
  { value: 'gg-voronoi', label: 'Ріст зерен · полікристал (Вороной)',
    description: 'Старт із готового полікристала: 120 зерен із прямими межами. Спершу розмір майже не змінюється — межі мають викривитися й вирівняти кути в потрійних стиках, і лише тоді починається ріст.',
    p: { mode: 'neighbor', neighborhood: 8, init: 'seeds', seeds: 120, q: 32, T: 0.35, L: 128 } },
  { value: 'gg-pin', label: 'Закріплення меж при T = 0',
    description: 'Той самий ріст із хаосу, але без теплових флуктуацій і з 4 сусідами. Межі вирівнюються вздовж осей ґратки, перестають рухатися, і ріст зупиняється задовго до одного зерна. Порівняйте з тим самим ростом при T = 0.35.',
    p: { mode: 'neighbor', neighborhood: 4, init: 'random', q: 16, T: 0, L: 96 } },
  { value: 'gg-stripe', label: 'Плоскі межі · смуги',
    description: 'Вісім паралельних смуг із плоскими межами. Кривини немає — немає й рушійної сили: межі лише тремтять від теплового шуму, а розмір зерна не росте.',
    p: { mode: 'neighbor', neighborhood: 4, init: 'stripe', q: 8, T: 0.2, L: 96 } },
  { value: 'th-ising', label: 'Термальний Поттс · q = 2 нижче T_c',
    description: 'При q = 2 модель Поттса збігається з моделлю Ізінга. Гартування з хаосу до T = 0.8 (0.71 T_c): два стани утворюють лабіринт доменів, який укрупнюється, параметр порядку m росте. Розмір L̄ тут мало показовий: два стани одразу утворюють домени на всю ґратку, тож стежте за E, B і m.',
    p: { mode: 'random', neighborhood: 4, init: 'random', q: 2, T: 0.8, L: 128 } },
  { value: 'th-below', label: 'Термальний Поттс · q = 10 нижче T_c',
    description: 'Десять станів, T = 0.6 (0.86 T_c). Усередині доменів видно теплові флуктуації — окремі комірки чужого стану, які виникають і зникають; самі домени при цьому ростуть.',
    p: { mode: 'random', neighborhood: 4, init: 'random', q: 10, T: 0.6, L: 128 } },
  { value: 'th-above', label: 'Термальний Поттс · q = 10 вище T_c',
    description: 'Ті самі десять станів при T = 0.8 (1.14 T_c). Далекого порядку немає: дрібні скупчення однакових станів виникають і розпадаються, m лишається біля нуля, розмір зерна не росте.',
    p: { mode: 'random', neighborhood: 4, init: 'random', q: 10, T: 0.8, L: 128 } },
  { value: 'custom', label: 'Власні параметри',
    description: 'Параметри, змінені вручну. Оберіть режим, сусідів, початковий стан і значення повзунків.' }
];

const MODE_OPTIONS = [
  {
    value: 'neighbor',
    label: 'Ріст зерен',
    description: 'Комірка пробує перейняти стан одного із сусідів, що мають інший стан (обраного випадково, з кратністю); комірка всередині зерна таких сусідів не має і не змінюється. Межі рухаються так, щоб їхня сумарна довжина зменшувалась, — кінетична модель кривинно-керованого росту зерен (Holm, Battaile, 2001). Нові орієнтації всередині зерна не виникають.'
  },
  {
    value: 'random',
    label: 'Термальний Поттс',
    description: 'Комірка пробує перейти в будь-який із q − 1 інших станів — звичайний алгоритм Метрополіса з рівноважним розподілом Больцмана. Нижче T_c система впорядковується, вище — лишається невпорядкованою; у 2D перехід неперервний при q ≤ 4 і першого роду при q > 4.'
  }
];

const NEIGH_OPTIONS = [
  {
    value: '4',
    label: '4 сусіди · фон Неймана',
    description: 'Взаємодія з 4 найближчими сусідами (праворуч, ліворуч, вгору, вниз) — стандартна квадратна ґратка. Для неї відома точна температура переходу. Межі зерен охоче лягають уздовж осей ґратки, тож при низькій T вони закріплюються.'
  },
  {
    value: '8',
    label: '8 сусідів · Мура',
    description: 'Додано 4 діагональні сусіди з вагою 1/√2. Енергія межі слабше залежить від її напрямку, межі плавніші, а при низькій ненульовій T закріплення на ґратці слабше. Розрахунок приблизно вдвічі повільніший.'
  }
];

const INIT_OPTIONS = [
  {
    value: 'random',
    label: 'Випадкове поле',
    description: 'Кожна комірка незалежно отримує випадковий стан із q можливих. Найбільша густина меж і найбільша ентропія; видно весь шлях укрупнення від самого початку.'
  },
  {
    value: 'seeds',
    label: 'Полікристал (Вороной)',
    description: 'Випадкові зародки розкидаються по ґратці, кожна комірка отримує стан найближчого зародка (діаграма Вороного). Виходить полікристал із прямими межами.'
  },
  {
    value: 'stripe',
    label: 'Смуги',
    description: 'Вертикальні смуги різних станів із невеликим шумом. Плоска межа не має кривини, тому не рухається — видно, що ріст зерен керується саме кривиною.'
  }
];

const PARAM_INFO = {
  L: {
    title: 'L · розмір ґратки',
    desc: 'Лінійний розмір квадратної ґратки з періодичними межами. Більший L — краща статистика зерен і повільніший розрахунок.',
    formula: 'N = L^2',
    notes: ['Зміна L починає дослід заново', 'Пам\'ять знімків історії ∝ L²']
  },
  q: {
    title: 'q · кількість станів',
    desc: 'Число можливих станів комірки (орієнтацій зерна). Що більше q, то рідше два сусідні зерна випадково мають однакову орієнтацію і зливаються.',
    formula: '\\sigma_i \\in \\{1, 2, \\ldots, q\\}',
    notes: ['q = 2 — модель Ізінга', 'Термальний режим: перехід неперервний при q ≤ 4 і першого роду при q > 4', 'q — число орієнтацій, а не число зерен']
  },
  T: {
    title: 'T · температура, J/k_B',
    desc: 'Температура в правилі Метрополіса, в одиницях енергії межі J. При T = 0 приймаються лише кроки, що не збільшують енергію, і межі можуть закріпитися на ґратці. У термальному режимі з 4 сусідами поруч показано відношення T/T_c.',
    formula: 'P = \\min\\left(1,\\; e^{-\\Delta E / T}\\right),\\qquad T_c = \\frac{1}{\\ln(1+\\sqrt{q})}',
    notes: ['T = 0: лише кроки з ΔE ≤ 0', 'T порядку 0.3–0.5: межі шорсткі, закріплення слабшає', 'Формула T_c точна лише для 4 сусідів у термальному режимі']
  },
  seeds: {
    title: 'зародків · Вороной',
    desc: 'Кількість зародків для старту «Полікристал (Вороной)». Більше зародків — дрібніші початкові зерна.',
    formula: '\\bar{L}_0 \\approx \\sqrt{L^2 / N_{\\text{зар}}}',
    notes: ['Діє лише для старту «Полікристал (Вороной)»', 'Якщо зародків більше, ніж q, сусідні зерна з однаковим станом зливаються']
  },
  mcs: {
    title: 'Швидкість часу',
    desc: 'Темп показу: 1× відповідає 2 MCS за кадр. На фізику не впливає. Якщо комп\'ютер не встигає, за кадр рахується менше кроків, а час на графіках лишається правильним.',
    formula: '1\\ \\text{MCS} = L^2\\ \\text{спроб}',
    notes: ['Можна змінювати під час досліду']
  },
  st_t: {
    title: 't · час',
    desc: 'Час у кроках Монте-Карло на вузол (MCS): один MCS — це L² спроб змінити стан, тобто в середньому одна спроба на кожну комірку.',
    formula: '1\\ \\text{MCS} = L^2\\ \\text{спроб}',
    notes: ['Шкала MCS не має прямого відповідника у фізичному часі']
  },
  obs_E: {
    title: 'E/N · енергія на вузол',
    desc: 'Енергія меж на одну комірку в одиницях J: зважена кількість пар сусідів із різними станами, поділена на N. Пов\'язана з густиною меж: E/N = 2B для 4 сусідів і (2 + √2)·B для 8. На графіку її немає: крива E повторювала б криву B.',
    formula: '\\frac{E}{N} = \\frac{1}{N} \\sum_{\\langle i,j\\rangle} w_{ij}\\,(1 - \\delta_{\\sigma_i,\\sigma_j})',
    notes: [
      'E = 0: одне зерно на всю ґратку',
      'Найбільше значення: 2 (4 сусіди) або 2 + √2 ≈ 3.41 (8 сусідів)',
      'У режимі «Ріст зерен» при низькій T спадає майже монотонно'
    ]
  },
  obs_B: {
    title: 'B · густина меж',
    desc: 'Частка пар сусідів із різними станами серед усіх пар (діагональні пари — з вагою 1/√2). Пропорційна сумарній довжині меж зерен.',
    formula: 'B = \\frac{\\sum w_{ij}\\,(1 - \\delta_{\\sigma_i,\\sigma_j})}{\\sum w_{ij}}',
    notes: [
      'B ≈ 1 − 1/q для випадкового поля',
      'B → 0 при повному впорядкуванні'
    ]
  },
  obs_S: {
    title: 'S/ln q · ентропія часток станів',
    desc: 'Ентропія Шеннона для часток станів на ґратці, поділена на ln q. Показує, наскільки рівні частки різних орієнтацій. Це не повна термодинамічна ентропія системи.',
    formula: '\\frac{S}{\\ln q} = -\\frac{1}{\\ln q}\\sum_{k=1}^{q} p_k \\ln p_k,\\quad p_k = \\frac{n_k}{N}',
    notes: [
      'S = 1: усі стани займають однакову частку',
      'S = 0: один стан займає всю ґратку',
      'Може довго лишатися високою: зерна укрупнюються, а частки орієнтацій майже рівні'
    ]
  },
  obs_m: {
    title: 'm · параметр порядку Поттса',
    desc: 'Частка найпоширенішого стану, перенормована так, щоб m = 0 при рівних частках і m = 1, коли один стан займає всю ґратку.',
    formula: 'm = \\frac{q\\, f_{\\max} - 1}{q - 1},\\quad f_{\\max} = \\frac{\\max_k n_k}{N}',
    notes: [
      'm ≈ 0: усі стани представлені порівну',
      'm = 1: одне зерно'
    ]
  },
  st_N: {
    title: 'N_d · кількість доменів',
    desc: 'Число зв\'язних областей з однаковим станом. Зв\'язність та сама, що й в енергії: через 4 або 8 сусідів. Окремі комірки чужого стану, які створює тепловий шум, теж рахуються як домени.',
    notes: ['При рості зерен спадає', 'При високій T велике через теплові флуктуації']
  },
  obs_L: {
    title: 'L̄ · розмір зерна',
    desc: 'Характерний лінійний розмір зерна через середню площу, зважену за площею. Великі зерна мають більшу вагу, тому поодинокі комірки теплового шуму майже не впливають.',
    formula: '\\bar{L} = \\sqrt{\\frac{\\sum_i A_i^2}{\\sum_i A_i}}',
    notes: [
      'Aᵢ — площа i-го домену в комірках',
      'При кривинно-керованому рості L̄ ~ t^(1/2)',
      'Коли лишається одне зерно, L̄ = L'
    ]
  },
  st_A: {
    title: 'A · частка прийнятих спроб',
    desc: 'Частка спроб змінити стан, прийнятих за останній кадр. У режимі «Ріст зерен» комірки всередині зерна не мають сусідів іншого стану — така спроба рахується як відхилена.',
    notes: ['Спадає разом із довжиною меж', 'A = 0 при T = 0 означає, що структура застигла']
  },
  kin_data: {
    title: 'L̄(t) у подвійних логарифмічних координатах',
    desc: 'Точки (log t, log L̄). Закон L̄ ~ t^n у таких координатах — пряма з нахилом n. Кольорові точки входять у фіт, сірі — ні.',
    formula: '\\log \\bar{L} = n \\log t + \\log A',
    notes: [
      'Показано всі записи з L̄ > 2',
      'Сірі точки на початку — перехідний етап до усталеного росту',
      'Сірі точки наприкінці — зерна вже сумірні з ґраткою (L̄ > L/4)'
    ]
  },
  kin_fit: {
    title: 'Фіт степеневого закону',
    desc: 'Пряма методом найменших квадратів через точки після перехідного етапу й до L̄ = L/4. Похибка n — формальна похибка фіту одного прогону: сусідні точки не є незалежними, тож справжній розкид між прогонами більший.',
    formula: '\\bar{L}(t) = A\\, t^{n},\\quad n_{\\text{теор}} = \\tfrac{1}{2}',
    notes: [
      'Початок фіту: 5 MCS (випадкове поле), 50 MCS (Вороной), 20 MCS (смуги)',
      'На ґратці при низькій T показник зазвичай менший за 1/2: межі частково закріплені',
      'Смуга навколо лінії — формальна похибка нахилу',
      'Сірий пунктир — нахил 1/2 для порівняння',
      'K і R² для L̄² — фіт прямої L̄² = C + K·t у тому самому вікні; вільний член C підбирається і збігається з L̄₀² лише наближено'
    ]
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
   МОНТУЄМО ВИПАДНІ СПИСКИ
   ============================================================ */
let scenDropdown, modeDropdown, neighDropdown, initDropdown;

function toCustom() {
  if (state.scen !== 'custom') { state.scen = 'custom'; if (scenDropdown) scenDropdown.setValue('custom'); }
}

/* Сценарій підставляє режим, сусідів, початок і значення повзунків. */
function applyScenario(v) {
  const sc = SCENARIOS.find(o => o.value === v);
  state.scen = v;
  if (sc && sc.p) for (const k in sc.p) state[k] = sc.p[k];
  syncControls();
  doReset();
}

function mountDropdowns() {
  scenDropdown = buildCustomDropdown({
    options: SCENARIOS, value: state.scen,
    onChange: val => { if (val !== 'custom') applyScenario(val); else state.scen = 'custom'; }
  });
  $('scenMount').appendChild(scenDropdown.element);

  modeDropdown = buildCustomDropdown({
    options: MODE_OPTIONS, value: state.mode,
    onChange: val => { state.mode = val; toCustom(); syncControls(); doReset(); }
  });
  $('modeMount').appendChild(modeDropdown.element);

  neighDropdown = buildCustomDropdown({
    options: NEIGH_OPTIONS, value: String(state.neighborhood),
    onChange: val => { state.neighborhood = +val; toCustom(); syncControls(); doReset(); }
  });
  $('neighMount').appendChild(neighDropdown.element);

  initDropdown = buildCustomDropdown({
    options: INIT_OPTIONS, value: state.init,
    onChange: val => { state.init = val; toCustom(); syncControls(); doReset(); warnSeeds($('seeds_slider')); }
  });
  $('initMount').appendChild(initDropdown.element);
}
const state = {
  scen: 'gg-random',
  L: 96, q: 16, T: 0.35,          // T — в одиницях J/k_B (J = 1)
  mcsPerFrame: 2, fps: 30, mcsIdx: 3,
  seeds: 80, neighborhood: 4,
  mode: 'neighbor', init: 'random',
  showBoundaries: true, smoothView: false,
  running: false,
  paramsLocked: false,    // після «Старт» параметри заблоковано до «Скинути»
  stopReason: '',         // 'one' | 'frozen' — дослід завершився сам
  step_counter: 0,
  lattice: null, palette: [], palette32: null,
  nb: null,               // таблиця сусідів: nb[i*K + k]
  sim_time: 0, time_max: 0,
  acc: 0, att: 0,
  lastNd: 0, lastE: 0, eRef: Infinity, eRefT: 0,
  last: null,             // величини останнього вимірювання
  measCount: 0, histStride: 1,   // у історію графіків іде кожне histStride-те вимірювання
  snapStats: [],          // величини, виміряні в момент кожного знімка
  snapInterval: 0, snapNext: 0, snapTail: false,   // сітка знімків за модельним часом
  grainView: 'L',         // 'L' — L̄(t); 'L2' — L̄² − L̄₀²
  // Історія величин — для графіків, завжди від t = 0
  history: { t:[], E:[], B:[], S:[], m:[], Nd:[], A:[] },
  grainHistory: { t:[], L:[] },
  // Знімки ґратки для повзунка часу — обмежена кількість
  snapshots: [],
  snapshotTimes: [],
  E_max: 1e-9,
  L_max: 1,
  scrub_index: null,      // індекс у snapshots
  hover_index: null,      // індекс у history
  needsRedraw: true,
  lastFrameTime: 0
};

/* ============================================================
   DOM
   ============================================================ */
const $ = id => document.getElementById(id);
const latticeCanvas = $('latticeCanvas');
const latticeCtx    = latticeCanvas.getContext('2d', {alpha: false});
const obsCanvas     = $('obsGraph');
const obsCtx        = obsCanvas.getContext('2d');
const grainCanvas   = $('grainGraph');
const grainCtx      = grainCanvas.getContext('2d');
const crosshairEl   = $('crosshairTooltip');

/* ============================================================
   ПАЛІТРА
   ============================================================ */
function hsl2rgb(h, s, l) {
  h = h / 360;
  const q = l < 0.5 ? l * (1 + s) : l + s - l * s;
  const p = 2 * l - q;
  const f = (t) => {
    if (t < 0) t += 1; if (t > 1) t -= 1;
    if (t < 1/6) return p + (q - p) * 6 * t;
    if (t < 1/2) return q;
    if (t < 2/3) return p + (q - p) * (2/3 - t) * 6;
    return p;
  };
  return [Math.round(f(h+1/3)*255), Math.round(f(h)*255), Math.round(f(h-1/3)*255)];
}
function buildPalette(q) {
  return Array.from({length: q}, (_, i) => hsl2rgb((i * 137.508) % 360, 0.74, 0.52));
}

/* ============================================================
   ҐРАТКА — утиліти
   ============================================================ */
const cell  = (x, y) => y * state.L + x;
const wrap  = (v, L) => ((v % L) + L) % L;

// Mulberry32 — простий швидкий генератор псевдовипадкових чисел.
let _seed = (Date.now() ^ (Math.random() * 0x7fffffff)) >>> 0;
function mulberry32() {
  let t = (_seed = (_seed + 0x6D2B79F5) >>> 0);
  t = Math.imul(t ^ (t >>> 15), t | 1);
  t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
  return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
}
const rng = mulberry32;
const rnd = n => Math.floor(rng() * n);

/* ============================================================
   ІНІЦІАЛІЗАЦІЯ
   ============================================================ */
function initRandom() {
  for (let i = 0; i < state.lattice.length; i++)
    state.lattice[i] = rnd(state.q);
}

function initSeeds() {
  const L = state.L;
  const n = Math.min(state.seeds, Math.floor(L * L / 2));
  // Унікальні позиції центрів (без повторів).
  const used = new Set();
  const centers = [];
  let safety = 0;
  while (centers.length < n && safety < n * 20) {
    safety++;
    const x = rnd(L), y = rnd(L);
    const key = y * L + x;
    if (used.has(key)) continue;
    used.add(key);
    // стани зародків — по колу з q можливих
    centers.push({ x, y, s: centers.length % state.q });
  }
  for (let y = 0; y < L; y++) for (let x = 0; x < L; x++) {
    let best = 0, bestD = Infinity;
    for (let k = 0; k < centers.length; k++) {
      let dx = Math.abs(x - centers[k].x); dx = Math.min(dx, L - dx);
      let dy = Math.abs(y - centers[k].y); dy = Math.min(dy, L - dy);
      const d = dx*dx + dy*dy;
      if (d < bestD) { bestD = d; best = k; }
    }
    state.lattice[cell(x, y)] = centers[best].s;
  }
}

function initStripe() {
  const L = state.L;
  // Не більше L/3 смуг: вужчі за 3 комірки смуги втрачають зміст.
  const nStripes = Math.min(state.q, Math.max(2, Math.floor(L / 3)));
  for (let y = 0; y < L; y++) for (let x = 0; x < L; x++)
    state.lattice[cell(x,y)] = rng() < 0.02 ? rnd(state.q) : Math.floor(x * nStripes / L);
}

/* Таблиця сусідів: для вузла i сусіди лежать у nb[i*K .. i*K+K-1].
   Порядок: 0 праворуч, 1 ліворуч, 2 вниз, 3 вгору,
            4 вниз-праворуч, 5 вгору-ліворуч, 6 вгору-праворуч, 7 вниз-ліворуч. */
function buildNeighbors() {
  const L = state.L, K = state.neighborhood, N = L * L;
  const nb = new Int32Array(N * K);
  for (let y = 0; y < L; y++) {
    const yp = (y + 1) % L, ym = (y + L - 1) % L;
    for (let x = 0; x < L; x++) {
      const xp = (x + 1) % L, xm = (x + L - 1) % L;
      const b = (y * L + x) * K;
      nb[b]   = y * L + xp;  nb[b+1] = y * L + xm;
      nb[b+2] = yp * L + x;  nb[b+3] = ym * L + x;
      if (K === 8) {
        nb[b+4] = yp * L + xp; nb[b+5] = ym * L + xm;
        nb[b+6] = ym * L + xp; nb[b+7] = yp * L + xm;
      }
    }
  }
  state.nb = nb;
  state.visited = new Uint8Array(N);
  state.queue = new Int32Array(N);
}

/* Починає дослід заново з поточних значень state. */
function doReset() {
  state.mcsPerFrame = MCS_MULT[state.mcsIdx] * MCS_BASE;
  state.palette = buildPalette(state.q);
  state.palette32 = new Uint32Array(state.q);
  for (let k = 0; k < state.q; k++) {
    const [r, g, b] = state.palette[k];
    state.palette32[k] = (255 << 24) | (b << 16) | (g << 8) | r;   // ABGR, little-endian
  }
  state.lattice = new Uint8Array(state.L * state.L);      // q ≤ 32
  buildNeighbors();
  state.sim_time = 0; state.time_max = 0; state.step_counter = 0;
  state.acc = 0; state.att = 0;
  state.history = { t:[], E:[], B:[], S:[], m:[], Nd:[], A:[] };
  state.grainHistory = { t:[], L:[] };
  state.snapshots = []; state.snapshotTimes = []; state.snapStats = [];
  state.last = null; state.measCount = 0; state.histStride = 1;
  state.snapInterval = 0; state.snapNext = 0; state.snapTail = false;
  state.E_max = 1e-9; state.L_max = 1;
  state.scrub_index = null;
  state.hover_index = null;
  state.stopReason = ''; state.eRef = Infinity; state.eRefT = 0; state.noFrozenStop = false;
  hideDone();

  if (state.init === 'seeds')  initSeeds();
  else if (state.init === 'stripe') initStripe();
  else initRandom();

  measure();
  updateScrubberUI();
  updateStatusPill();
  redrawAll();
}

/* ============================================================
   МК-КРОК
   ============================================================
   Енергія в одиницях J: кожна пара сусідів із різними станами
   дає внесок 1 (ортогональна) або 1/√2 (діагональна, лише для
   8 сусідів). Спроба рахується завжди, навіть якщо пропозиції
   немає (у режимі «Ріст зерен» — комірка всередині зерна).
   ============================================================ */
const DIAG_W = 1 / Math.SQRT2;

const MCS_MULT = [0.15, 0.3, 0.6, 1, 2, 4, 8, 16, 32];    // множник темпу показу
const MCS_BASE = 2;                                       // 1× = 2 MCS на кадр при 30 кадр/с
const FRAME_BUDGET_MS = 26;                               // довше за кадр не рахуємо

function mcAttempts(n) {
  const N = state.L * state.L, K = state.neighborhood;
  const nb = state.nb, lat = state.lattice, q = state.q, T = state.T;
  const nbrMode = state.mode === 'neighbor';
  let acc = 0;
  for (let a = 0; a < n; a++) {
    const p = (rng() * N) | 0, old = lat[p], base = p * K;
    let next;
    if (nbrMode) {
      // стан випадкового сусіда серед тих, що відрізняються від old (з кратністю)
      let c = 0;
      for (let k = 0; k < K; k++) if (lat[nb[base + k]] !== old) c++;
      if (c === 0) continue;
      let r = (rng() * c) | 0;
      next = old;
      for (let k = 0; k < K; k++) {
        const s = lat[nb[base + k]];
        if (s !== old) { if (r === 0) { next = s; break; } r--; }
      }
    } else {
      // рівномірно з q − 1 станів, крім поточного
      next = (rng() * (q - 1)) | 0;
      if (next >= old) next++;
    }
    // ΔE = Σ w·([σ = old] − [σ = next])
    let dE = 0;
    for (let k = 0; k < 4; k++) {
      const s = lat[nb[base + k]];
      if (s === old) dE += 1; else if (s === next) dE -= 1;
    }
    if (K === 8) for (let k = 4; k < 8; k++) {
      const s = lat[nb[base + k]];
      if (s === old) dE += DIAG_W; else if (s === next) dE -= DIAG_W;
    }
    if (dE <= 1e-12 || (T > 0 && rng() < Math.exp(-dE / T))) { lat[p] = next; acc++; }
  }
  state.att += n; state.acc += acc;
}

function mcStep() {
  const N = state.L * state.L;
  const target = Math.max(1, Math.round(state.mcsPerFrame * N));
  const t0 = performance.now();
  let done = 0;
  while (done < target) {
    const n = Math.min(8192, target - done);
    mcAttempts(n); done += n;
    if (performance.now() - t0 > FRAME_BUDGET_MS) break;
  }
  state.sim_time += done / N;
  state.step_counter += done;
  state.time_max = Math.max(state.time_max, state.sim_time);
}

/* ============================================================
   ВИМІРЮВАННЯ  (зберігає знімок для повзунка часу)
   ============================================================ */
function measure() {
  const L = state.L, N = L * L, lat = state.lattice, nb = state.nb, K = state.neighborhood;
  // Зважена кількість пар із різними станами; кожну пару рахуємо один раз.
  let diffW = 0;
  for (let i = 0; i < N; i++) {
    const s = lat[i], b = i * K;
    if (lat[nb[b]]     !== s) diffW += 1;
    if (lat[nb[b + 2]] !== s) diffW += 1;
    if (K === 8) {
      if (lat[nb[b + 4]] !== s) diffW += DIAG_W;
      if (lat[nb[b + 6]] !== s) diffW += DIAG_W;
    }
  }
  const bondsW = N * (K === 8 ? 2 + 2 * DIAG_W : 2);
  const E = diffW / N;          // енергія на вузол, в одиницях J
  const B = diffW / bondsW;     // частка пар із різними станами

  const counts = new Int32Array(state.q);
  for (let i = 0; i < N; i++) counts[lat[i]]++;
  let S = 0, maxC = 0;
  for (let k = 0; k < state.q; k++) {
    const c = counts[k];
    if (c > maxC) maxC = c;
    if (c > 0) { const p = c / N; S -= p * Math.log(p); }
  }
  const Sn = state.q > 1 ? S / Math.log(state.q) : 0;
  const m  = state.q > 1 ? Math.max(0, (state.q * (maxC / N) - 1) / (state.q - 1)) : 1;

  // Домени — зв'язні області однакового стану; зв'язність та сама, що в енергії.
  const visited = state.visited, queue = state.queue;
  visited.fill(0);
  let Nd = 0, sumA = 0, sumA2 = 0;
  for (let start = 0; start < N; start++) {
    if (visited[start]) continue;
    Nd++;
    const s = lat[start];
    let head = 0, tail = 0;
    queue[tail++] = start; visited[start] = 1;
    while (head < tail) {
      const b = queue[head++] * K;
      for (let k = 0; k < K; k++) {
        const pp = nb[b + k];
        if (!visited[pp] && lat[pp] === s) { visited[pp] = 1; queue[tail++] = pp; }
      }
    }
    sumA += tail; sumA2 += tail * tail;
  }
  const Lbar = sumA > 0 ? Math.sqrt(sumA2 / sumA) : 0;
  const A = state.att > 0 ? state.acc / state.att : 0;
  state.acc = 0; state.att = 0;
  state.lastNd = Nd; state.lastE = E;

  state.last = { t: state.sim_time, E, B, S: Sn, m, Nd, L: Lbar, A };
  if (E > state.E_max) state.E_max = E;
  if (Lbar > state.L_max) state.L_max = Lbar;

  // У історію графіків іде кожне histStride-те вимірювання — так точки лишаються
  // рівномірними за номером вимірювання й після прорідження.
  const h = state.history, gh = state.grainHistory;
  if (state.measCount % state.histStride === 0) {
    h.t.push(state.sim_time);
    h.E.push(E); h.B.push(B); h.S.push(Sn); h.m.push(m); h.Nd.push(Nd); h.A.push(A);
    gh.t.push(state.sim_time); gh.L.push(Lbar);
    if (h.t.length > HIST_CAP) thinHistory();
  }
  state.measCount++;

  pushSnapshot(false);

  updateStatsPanel();
}

/* Історія величин не росте безмежно: коли записів більше за HIST_CAP, лишаємо кожен другий
   і вдвічі рідше записуємо нові — точки лишаються рівномірними. */
const HIST_CAP = 6000;
function thinHistory() {
  const h = state.history, gh = state.grainHistory;
  for (const arr of [h.t, h.E, h.B, h.S, h.m, h.Nd, h.A, gh.t, gh.L]) {
    let w = 0;
    for (let r = 0; r < arr.length; r += 2) arr[w++] = arr[r];
    arr.length = w;
  }
  state.histStride *= 2;
  state.hover_index = null;
}

/* ---------- знімки ґратки для повзунка часу ----------
   Знімки зберігаються рівномірно за модельним часом, як у моделях ротаторів.
   Спершу знімок пишеться на кожному вимірюванні. Коли їх стає більше за ліміт
   пам'яті, лишається кожен другий, а інтервал між новими подвоюється — тож
   початок і кінець прогону зберігаються однаково густо. Разом зі знімком
   зберігаються величини, виміряні саме в цей момент.
   force — знімок поза сіткою (пауза, автозупинка): він тимчасовий і зникає,
   щойно з'являється наступний звичайний. */
function snapMax() { return Math.max(80, Math.min(1200, Math.floor(50e6 / (state.L * state.L)))); }
function pushSnapshot(force) {
  const st = state.snapshotTimes, t = state.sim_time, tail = state.snapTail ? 1 : 0;
  const nReg = st.length - tail;
  const offGrid = state.snapInterval > 0 && t < state.snapNext - 1e-9 * Math.max(1, t);
  if (nReg > 0) {
    if (t <= st[nReg - 1]) return;
    if (!force && offGrid) return;
  }
  if (tail) { state.snapshots.pop(); st.pop(); state.snapStats.pop(); state.snapTail = false; }
  state.snapshots.push(new Uint8Array(state.lattice));
  st.push(t);
  state.snapStats.push(state.last);
  if (force && offGrid) { state.snapTail = true; return; }
  state.snapNext = t + state.snapInterval;
  if (st.length <= snapMax()) return;
  // прорідження: лишаються знімки з парними номерами, крок подвоюється
  const n = st.length, step = (st[n - 1] - st[0]) / (n - 1);
  const ns = [], nt = [], nv = [];
  for (let i = 0; i < n; i += 2) { ns.push(state.snapshots[i]); nt.push(st[i]); nv.push(state.snapStats[i]); }
  state.snapshots = ns; state.snapshotTimes = nt; state.snapStats = nv;
  state.snapInterval = Math.max(2 * state.snapInterval, 2 * step);
  state.snapNext = nt[nt.length - 1] + state.snapInterval;
}
function forceSnapshot() { if (state.last) pushSnapshot(true); }
/* Панель показує величини вибраного знімка або останнього вимірювання. */
function updateStatsPanel() {
  const v = (state.scrub_index !== null && state.snapStats[state.scrub_index]) || state.last;
  if (!v) return;
  $('stat_t').textContent = v.t.toFixed(1);
  $('stat_E').textContent = v.E.toFixed(4);
  $('stat_B').textContent = v.B.toFixed(4);
  $('stat_S').textContent = v.S.toFixed(4);
  $('stat_m').textContent = v.m.toFixed(4);
  $('stat_N').textContent = v.Nd;
  $('stat_L').innerHTML   = v.L.toFixed(1) + '<span class="small">кл</span>';
  $('stat_A').textContent = (v.A * 100 < 10 && v.A > 0 ? (v.A * 100).toFixed(1) : Math.round(v.A * 100)) + '%';
  $('stat_step').textContent = Math.round(v.t * state.L * state.L).toLocaleString('uk-UA');
  $('stat_mode').textContent = state.mode === 'neighbor' ? 'ріст зерен' : 'термальний Поттс';
}

/* Дослід завершується сам лише у двох випадках:
   'one'    — лишилося одне зерно;
   'frozen' — при T = 0 енергія не зменшується вже FROZEN_MCS кроків. */
const FROZEN_MCS = 300;
function stopReasonNow() {
  // одне зерно — кінцевий стан лише там, де нові стани не виникають:
  // у режимі «Ріст зерен» або при T = 0; у термальному режимі при T > 0 флуктуації їх створюють знову
  if (state.lastNd <= 1 && (state.mode === 'neighbor' || state.T === 0)) return 'one';
  if (state.T === 0 && !state.noFrozenStop) {
    if (state.lastE < state.eRef - 1e-12) { state.eRef = state.lastE; state.eRefT = state.sim_time; }
    else if (state.sim_time - state.eRefT >= FROZEN_MCS) return 'frozen';
  }
  return '';
}
function showDone(why) {
  const el = $('doneStrip');
  if (!el) return;
  el.innerHTML = '<span class="done-text">' + (why === 'one'
    ? '<b>Лишилося одне зерно.</b> Один стан зайняв усю ґратку, m = 1. Щоб почати новий дослід, натисніть «Скинути».'
    : '<b>Енергія більше не зменшується.</b> При T = 0 вона не змінилась за ' + FROZEN_MCS + ' MCS: межі, найімовірніше, закріпилися на ґратці або стали плоскими. Окремі комірки ще можуть змінювати стан без зміни енергії. «Старт» продовжить дослід уже без цієї зупинки; щоб почати заново з вищою T, натисніть «Скинути».') + '</span>' + '<button type="button" class="done-close" aria-label="Сховати повідомлення" title="Сховати">×</button>';
  el.hidden = false;
}
function hideDone() { const el = $('doneStrip'); if (el) el.hidden = true; }

/* ============================================================
   МАЛЮВАННЯ ҐРАТКИ  (підтримує scrub_index)
   ============================================================ */
function latticeToDraw() {
  if (state.scrub_index !== null) {
    const snap = state.snapshots[state.scrub_index];
    if (snap) return snap;
  }
  return state.lattice;
}

function drawLattice() {
  const dpr = window.devicePixelRatio || 1;
  const cw = latticeCanvas.offsetWidth  || 640;
  const ch = latticeCanvas.offsetHeight || 520;
  const w = Math.round(cw * dpr), h = Math.round(ch * dpr);
  if (latticeCanvas.width !== w || latticeCanvas.height !== h) {
    latticeCanvas.width = w; latticeCanvas.height = h;
  }
  const ctx = latticeCtx, L = state.L;
  const lat = latticeToDraw();
  const style = getComputedStyle(document.documentElement);
  ctx.fillStyle = style.getPropertyValue('--surface').trim() || '#f5f5f7';
  ctx.fillRect(0, 0, w, h);

  const sc = Math.min(w, h) / L;
  const ox = (w - sc * L) / 2, oy = (h - sc * L) / 2;

  ctx.imageSmoothingEnabled = !!state.smoothView;
  if (!drawLattice.off || drawLattice.off.width !== L) {
    drawLattice.off = document.createElement('canvas');
    drawLattice.off.width = L; drawLattice.off.height = L;
    drawLattice.octx = drawLattice.off.getContext('2d');
    drawLattice.img = drawLattice.octx.createImageData(L, L);
    drawLattice.px = new Uint32Array(drawLattice.img.data.buffer);
  }
  const px = drawLattice.px, pal = state.palette32, nq = pal.length;
  for (let i = 0; i < lat.length; i++) px[i] = pal[lat[i] % nq];
  drawLattice.octx.putImageData(drawLattice.img, 0, 0);
  ctx.drawImage(drawLattice.off, ox, oy, sc*L, sc*L);

  if (state.showBoundaries && sc >= 1.4) {
    ctx.fillStyle = 'rgba(130,40,45,0.70)';
    const lw = Math.max(1, Math.floor(sc * 0.12));
    for (let y = 0; y < L; y++) for (let x = 0; x < L; x++) {
      const s = lat[cell(x,y)];
      const px = ox + x*sc, py = oy + y*sc;
      if (lat[cell(wrap(x+1,L), y)] !== s)  ctx.fillRect(px+sc-lw, py, lw, sc);
      if (lat[cell(x, wrap(y+1,L))] !== s)  ctx.fillRect(px, py+sc-lw, sc, lw);
    }
    // Діагональні межі (лише для 8-сусідства) — короткі сегменти на кутах,
    // щоб візуалізація узгоджувалася зі зваженою 8-зв'язною енергією.
    if (state.neighborhood === 8) {
      ctx.save();
      ctx.strokeStyle = 'rgba(130,40,45,0.70)';
      ctx.lineWidth = lw;
      ctx.lineCap = 'round';
      const d = sc * 0.32;
      ctx.beginPath();
      for (let y = 0; y < L; y++) for (let x = 0; x < L; x++) {
        const s = lat[cell(x,y)];
        const px = ox + x*sc, py = oy + y*sc;
        // головна діагональ → правий-нижній кут
        if (lat[cell(wrap(x+1,L), wrap(y+1,L))] !== s) {
          ctx.moveTo(px+sc-d, py+sc); ctx.lineTo(px+sc, py+sc-d);
        }
        // антидіагональ → правий-верхній кут
        if (lat[cell(wrap(x+1,L), wrap(y-1,L))] !== s) {
          ctx.moveTo(px+sc-d, py); ctx.lineTo(px+sc, py+d);
        }
      }
      ctx.stroke();
      ctx.restore();
    }
  }
}

/* ============================================================
   ГРАФІКИ
   ============================================================ */
const cssv = n => getComputedStyle(document.documentElement).getPropertyValue(n).trim();
const fmtTime = v => (v === 0 ? '0' : v >= 100 ? String(Math.round(v)) : v >= 10 ? v.toFixed(1) : v.toFixed(2));
function timeTicks(ctx, dpr, pL, iW, yBase, xMin, xRange) {
  ctx.save();
  ctx.font = `${10*dpr}px Inter,sans-serif`; ctx.fillStyle = cssv('--text-mute');
  ctx.textAlign = 'center'; ctx.textBaseline = 'top';
  for (let i = 0; i <= 4; i++) ctx.fillText(fmtTime(xMin + xRange * i / 4), pL + iW * i / 4, yBase + 4 * dpr);
  ctx.restore();
}

function resizeCanvas(canvas) {
  const dpr = window.devicePixelRatio || 1;
  const w = Math.round((canvas.offsetWidth  || 500) * dpr);
  const h = Math.round((canvas.offsetHeight || 280) * dpr);
  if (canvas.width !== w || canvas.height !== h) { canvas.width=w; canvas.height=h; }
}

function drawGraph(canvas, ctx, series, xArr, yLabel) {
  resizeCanvas(canvas);
  const W = canvas.width, H = canvas.height;
  const dpr = window.devicePixelRatio || 1;
  ctx.clearRect(0,0,W,H);
  ctx.fillStyle = cssv('--surface') || '#f5f5f7';
  ctx.fillRect(0,0,W,H);

  if (!xArr || xArr.length < 2) return;
  const pL=52*dpr, pR=18*dpr, pT=14*dpr, pB=32*dpr;
  const iW=W-pL-pR, iH=H-pT-pB;

  // X-вісь завжди від 0 до sim_time (весь діапазон)
  const xMin = 0;
  const xMax = Math.max(state.sim_time, xArr[xArr.length-1], 1);
  const xRange = xMax - xMin;

  // осі
  ctx.strokeStyle=cssv('--line'); ctx.lineWidth=1*dpr;
  ctx.beginPath(); ctx.moveTo(pL,pT); ctx.lineTo(pL,H-pB); ctx.lineTo(W-pR,H-pB); ctx.stroke();

  // y-мітки
  ctx.font=`${10*dpr}px Inter,sans-serif`;
  ctx.textAlign='right'; ctx.textBaseline='middle';
  for (let i=0;i<=4;i++) {
    const y=H-pB-iH*i/4;
    ctx.strokeStyle=cssv('--line'); ctx.lineWidth=0.5*dpr;
    ctx.beginPath(); ctx.moveTo(pL,y); ctx.lineTo(W-pR,y); ctx.stroke();
    ctx.fillStyle=cssv('--text-mute');
    ctx.fillText((i/4).toFixed(2), pL-5*dpr, y);
  }
  timeTicks(ctx, dpr, pL, iW, H-pB, xMin, xRange);

  // підписи осей
  ctx.fillStyle=cssv('--text-dim'); ctx.font=`${9*dpr}px Inter,sans-serif`;
  ctx.textAlign='right'; ctx.textBaseline='bottom';
  ctx.fillText('t, MCS', W-pR, H-2*dpr);
  ctx.save(); ctx.translate(12*dpr, (H+pT)/2); ctx.rotate(-Math.PI/2);
  ctx.textAlign='center'; ctx.fillText(yLabel, 0, 0); ctx.restore();

  // серії
  for (const {data, color, normFn} of series) {
    if (!data || data.length < 2) continue;
    ctx.strokeStyle=color; ctx.lineWidth=1.8*dpr; ctx.beginPath();
    data.forEach((v, i) => {
      const x = pL + iW * ((xArr[i] - xMin) / xRange);
      const y = H-pB - iH * Math.max(0, Math.min(1, normFn(v)));
      i===0 ? ctx.moveTo(x,y) : ctx.lineTo(x,y);
    });
    ctx.stroke();
  }

  // crosshair (hover_index = індекс в history)
  const ci = state.hover_index !== null ? state.hover_index : null;
  if (ci !== null && ci >= 0 && ci < xArr.length) {
    const x = pL + iW * ((xArr[ci] - xMin) / xRange);
    ctx.save();
    ctx.strokeStyle=cssv('--accent'); ctx.lineWidth=1.5*dpr;
    ctx.setLineDash([3*dpr,3*dpr]); ctx.globalAlpha=0.6;
    ctx.beginPath(); ctx.moveTo(x,pT); ctx.lineTo(x,H-pB); ctx.stroke();
    ctx.setLineDash([]); ctx.globalAlpha=0.9;
    ctx.fillStyle=cssv('--accent');
    ctx.beginPath(); ctx.arc(x, pT+3*dpr, 3*dpr, 0, Math.PI*2); ctx.fill();
    ctx.restore();
  }

  // scrubber crosshair (за часом зі snapshotTimes)
  if (state.scrub_index !== null && state.snapshotTimes.length > 0) {
    const snapIdx = Math.max(0, Math.min(state.scrub_index, state.snapshotTimes.length - 1));
    const snapT = state.snapshotTimes[snapIdx];
    const x = pL + iW * ((snapT - xMin) / xRange);
    ctx.save();
    ctx.strokeStyle=cssv('--accent'); ctx.lineWidth=1.5*dpr;
    ctx.setLineDash([4*dpr,3*dpr]); ctx.globalAlpha=0.55;
    ctx.beginPath(); ctx.moveTo(x,pT); ctx.lineTo(x,H-pB); ctx.stroke();
    ctx.setLineDash([]); ctx.globalAlpha=0.85;
    ctx.fillStyle=cssv('--accent');
    ctx.beginPath(); ctx.arc(x, pT+3*dpr, 3*dpr, 0, Math.PI*2); ctx.fill();
    ctx.restore();
  }
}

function drawObsGraph() {
  const h = state.history;
  if (!h.t.length) return;
  const eMax = state.E_max; // глобальний максимум з початку
  drawGraph(obsCanvas, obsCtx, [
    { data: h.B, color: cssv('--c-B'), normFn: v => v        },
    { data: h.S, color: cssv('--c-S'), normFn: v => v        },
    { data: h.m, color: cssv('--c-M'), normFn: v => v        },
  ], h.t, 'норм. величини');
}

function drawGrainGraph() {
  const gh = state.grainHistory;
  if (!gh.t.length) return;
  const sq = state.grainView === 'L2', L0 = gh.L[0] || 0;
  const val = v => (sq ? v * v - L0 * L0 : v);               // L̄₀ — виміряний розмір при t = 0
  // шкала: для L̄ — від 0 до найбільшого значення; для L̄² − L̄₀² — з від'ємною частиною,
  // якщо розмір зерна падав нижче початкового (тоді різниця від'ємна, і її видно як є)
  let yLo = 0, yHi = state.L_max;
  if (sq) {
    let lo = 0, hi = 1e-9;
    for (const v of gh.L) { const q = val(v); if (q < lo) lo = q; if (q > hi) hi = q; }
    yLo = lo; yHi = hi;
    if (lo < 0) {                                              // чотири поділки з поділкою на нулі
      const nice = x => { const e = Math.pow(10, Math.floor(Math.log10(x))), m = x / e; return (m <= 1 ? 1 : m <= 2 ? 2 : m <= 5 ? 5 : 10) * e; };
      let u = nice((hi - lo) / 4);
      while (Math.ceil(hi / u - 1e-9) + Math.ceil(-lo / u - 1e-9) > 4) u = nice(u * 1.01);
      yLo = -Math.ceil(-lo / u - 1e-9) * u; yHi = yLo + 4 * u;
    }
  }
  const yN = q => Math.max(0, Math.min(1, (q - yLo) / (yHi - yLo)));
  resizeCanvas(grainCanvas);
  const W=grainCanvas.width, H=grainCanvas.height, dpr=window.devicePixelRatio||1;
  const ctx=grainCtx;
  ctx.clearRect(0,0,W,H);
  ctx.fillStyle=cssv('--surface')||'#f5f5f7'; ctx.fillRect(0,0,W,H);
  if (gh.t.length < 2) return;
  const pL=52*dpr,pR=18*dpr,pT=14*dpr,pB=32*dpr;
  const iW=W-pL-pR, iH=H-pT-pB;

  // X-вісь від 0 до sim_time
  const xMin=0, xMax=Math.max(state.sim_time, gh.t[gh.t.length-1], 1);
  const xRange=xMax-xMin;

  ctx.strokeStyle=cssv('--line'); ctx.lineWidth=1*dpr;
  ctx.beginPath(); ctx.moveTo(pL,pT); ctx.lineTo(pL,H-pB); ctx.lineTo(W-pR,H-pB); ctx.stroke();
  ctx.font=`${10*dpr}px Inter,sans-serif`;
  ctx.textAlign='right'; ctx.textBaseline='middle';
  for (let i=0;i<=4;i++) {
    const y=H-pB-iH*i/4;
    ctx.strokeStyle=cssv('--line'); ctx.lineWidth=0.5*dpr;
    ctx.beginPath(); ctx.moveTo(pL,y); ctx.lineTo(W-pR,y); ctx.stroke();
    ctx.fillStyle=cssv('--text-mute');
    const tick = yLo + (yHi - yLo) * i / 4;
    ctx.fillText(sq ? (Math.abs(yHi - yLo) >= 20 ? String(Math.round(tick)) : tick.toFixed(1)) : tick.toFixed(1), pL-5*dpr, y);
  }
  timeTicks(ctx, dpr, pL, iW, H-pB, xMin, xRange);
  ctx.fillStyle=cssv('--text-dim'); ctx.font=`${9*dpr}px Inter,sans-serif`;
  ctx.textAlign='right'; ctx.textBaseline='bottom';
  ctx.fillText('t, MCS', W-pR, H-2*dpr);
  ctx.save(); ctx.translate(12*dpr,(H+pT)/2); ctx.rotate(-Math.PI/2);
  ctx.textAlign='center'; ctx.fillText(sq ? 'L̄² − L̄₀², кл²' : 'L̄, кл.', 0, 0); ctx.restore();

  if (yLo < 0) {                                               // нульова лінія: нижче неї L̄ < L̄₀
    const y0 = H-pB-iH*yN(0);
    ctx.save(); ctx.strokeStyle=cssv('--text-mute'); ctx.lineWidth=1*dpr;
    ctx.beginPath(); ctx.moveTo(pL,y0); ctx.lineTo(W-pR,y0); ctx.stroke(); ctx.restore();
  }
  ctx.strokeStyle=cssv('--c-L'); ctx.lineWidth=1.8*dpr; ctx.beginPath();
  gh.L.forEach((v,i)=>{
    const x=pL+iW*((gh.t[i]-xMin)/xRange);
    const y=H-pB-iH*yN(val(v));
    i===0?ctx.moveTo(x,y):ctx.lineTo(x,y);
  });
  ctx.stroke();

  // у вигляді L̄² − L̄₀² — пряма фіту L̄² = C + K·t у вікні фіту: параболічний закон дає пряму
  if (sq) {
    const f = fitPowerLaw();
    if (f && !f.insufficient && Number.isFinite(f.K)) {
      const t1 = Math.pow(10, f.fitPoints[0][0]), t2 = Math.pow(10, f.fitPoints[f.fitPoints.length - 1][0]);
      const Y = t => H-pB-iH*yN(f.C0 + f.K * t - L0 * L0);
      ctx.save(); ctx.strokeStyle=cssv('--c-S'); ctx.lineWidth=1.6*dpr; ctx.setLineDash([5*dpr,4*dpr]);
      ctx.beginPath(); ctx.moveTo(pL+iW*((t1-xMin)/xRange), Y(t1)); ctx.lineTo(pL+iW*((t2-xMin)/xRange), Y(t2)); ctx.stroke(); ctx.restore();
    }
  }

  // hover crosshair
  if (state.hover_index !== null && state.hover_index < gh.t.length) {
    const x=pL+iW*((gh.t[state.hover_index]-xMin)/xRange);
    ctx.save(); ctx.strokeStyle=cssv('--accent'); ctx.lineWidth=1.5*dpr;
    ctx.setLineDash([3*dpr,3*dpr]); ctx.globalAlpha=0.6;
    ctx.beginPath(); ctx.moveTo(x,pT); ctx.lineTo(x,H-pB); ctx.stroke();
    ctx.setLineDash([]); ctx.globalAlpha=0.9;
    ctx.fillStyle=cssv('--accent');
    ctx.beginPath(); ctx.arc(x, pT+3*dpr, 3*dpr, 0, Math.PI*2); ctx.fill();
    ctx.restore();
  }
  // scrubber crosshair
  if (state.scrub_index !== null && state.snapshotTimes.length > 0) {
    const snapIdx = Math.max(0, Math.min(state.scrub_index, state.snapshotTimes.length - 1));
    const snapT = state.snapshotTimes[snapIdx];
    const x=pL+iW*((snapT-xMin)/xRange);
    ctx.save(); ctx.strokeStyle=cssv('--accent'); ctx.lineWidth=1.5*dpr;
    ctx.setLineDash([4*dpr,3*dpr]); ctx.globalAlpha=0.55;
    ctx.beginPath(); ctx.moveTo(x,pT); ctx.lineTo(x,H-pB); ctx.stroke();
    ctx.setLineDash([]); ctx.globalAlpha=0.85;
    ctx.fillStyle=cssv('--accent');
    ctx.beginPath(); ctx.arc(x, pT+3*dpr, 3*dpr, 0, Math.PI*2); ctx.fill();
    ctx.restore();
  }
}

function redrawAll() {
  drawLattice(); drawObsGraph(); drawGrainGraph();
  drawKineticsGraph();
  state.needsRedraw = false;
}

/* ============================================================
   vi. ЛІНІЙНА РЕГРЕСІЯ У LOG-LOG ДЛЯ ЗАКОНУ L̄ ~ t^n
   ============================================================ */
function fitPowerLaw() {
  // Фіт по точках після transient periods.
  // Для нуклеаційного старту перші ~50 MCS — incubation: межі ще прямі,
  // кривинно-керований рух не запустився. Викидаємо їх (стандартна
  // практика Anderson-Srolovitz 1984, Holm-Glazier-Srolovitz 1991).
  const gh = state.grainHistory;
  const tArr = gh.t, lArr = gh.L;

  const L_high = state.L / 4;

  // Поріг transient: чим складніший старт — тим більший
  //   випадкове поле: майже нема transient → t_min = 5
  //   нуклеація:     великий incubation → t_min = 50
  //   смуги:         помірний transient → t_min = 20
  let t_min;
  if (state.init === 'seeds')      t_min = 50;
  else if (state.init === 'stripe') t_min = 20;
  else                              t_min = 5;

  // Усі точки (для розсіювання на графіку)
  const allPts = [];
  // Точки що йдуть у фіт (після transient)
  const fitPts = [];

  for (let i = 0; i < tArr.length; i++) {
    if (tArr[i] > 0 && lArr[i] > 2) {
      const p = [Math.log10(tArr[i]), Math.log10(lArr[i])];
      allPts.push(p);
      // У фіт — точки після перехідного етапу (t ≥ t_min) і до L̄ = L/4:
      // далі зерна сумірні з ґраткою, і закон росту спотворюється.
      if (tArr[i] >= t_min && lArr[i] <= L_high) fitPts.push(p);
    }
  }

  if (fitPts.length < 8) {
    return { points: allPts, fitPoints: fitPts, L_high, t_min,
             insufficient: true };
  }

  // y = slope·x + intercept (МНК) — тільки на fitPts
  let sx=0, sy=0, sxx=0, sxy=0;
  const n = fitPts.length;
  for (const [x, y] of fitPts) { sx+=x; sy+=y; sxx+=x*x; sxy+=x*y; }
  const denom = n*sxx - sx*sx;
  if (Math.abs(denom) < 1e-12) return null;
  const slope = (n*sxy - sx*sy) / denom;
  const intercept = (sy - slope*sx) / n;

  // Закон із початковим розміром: L̄² = L̄₀² + K·t — лінійна регресія L̄² від t у тому самому вікні
  let qx = 0, qy = 0, qxx = 0, qxy = 0, qyy = 0;
  for (const [x, y] of fitPts) { const t = Math.pow(10, x), l2 = Math.pow(10, 2 * y); qx += t; qy += l2; qxx += t * t; qxy += t * l2; qyy += l2 * l2; }
  const qden = n * qxx - qx * qx;
  const K = Math.abs(qden) > 1e-12 ? (n * qxy - qx * qy) / qden : NaN;
  const qTot = qyy - qy * qy / n;
  const r2sq = (qTot > 1e-12 && Number.isFinite(K)) ? Math.max(0, (K * (qxy - qx * qy / n)) / qTot) : NaN;

  const meanX = sx / n, meanY = sy / n;
  let ssTot = 0, ssRes = 0, sxx_centered = 0;
  for (const [x, y] of fitPts) {
    const yHat = slope*x + intercept;
    ssRes += (y - yHat) * (y - yHat);
    ssTot += (y - meanY) * (y - meanY);
    sxx_centered += (x - meanX) * (x - meanX);
  }
  const r2 = ssTot > 1e-12 ? 1 - ssRes/ssTot : 0;

  const dof = Math.max(1, n - 2);
  const sigma2 = ssRes / dof;
  const seSlope = sxx_centered > 1e-12 ? Math.sqrt(sigma2 / sxx_centered) : 0;
  const tCrit = 1.96 + 2 / Math.max(5, n);
  const ciSlope = tCrit * seSlope;

  return {
    n: slope,
    n_ci: ciSlope,
    A: Math.pow(10, intercept),
    r2,
    K, r2sq, C0: Number.isFinite(K) ? (qy - K * qx) / n : NaN,
    count: n,
    points: allPts,        // ВСІ для розсіювання
    fitPoints: fitPts,     // підмножина для фіту (після transient)
    L_high,
    t_min                  // межа transient
  };
}

function drawKineticsGraph() {
  const canvas = $('kinGraph');
  const ctx = canvas.getContext('2d');
  resizeCanvas(canvas);
  const W = canvas.width, H = canvas.height, dpr = window.devicePixelRatio || 1;
  ctx.clearRect(0,0,W,H);
  ctx.fillStyle = cssv('--surface') || '#f5f5f7';
  ctx.fillRect(0,0,W,H);

  const fit = fitPowerLaw();
  const pts = fit ? fit.points : [];

  // UI блок підсумків
  const st = $('kin_status');
  if (fit && !fit.insufficient) {
    const ci = fit.n_ci || 0;
    // показуємо n ± CI
    $('kin_n').textContent  = fit.n.toFixed(3) + ' ± ' + ci.toFixed(3);
    $('kin_A').textContent  = fit.A.toFixed(3);
    $('kin_r2').textContent = fit.r2.toFixed(4);
    $('kin_K').textContent = Number.isFinite(fit.K) ? fit.K.toPrecision(3) : '—';
    $('kin_r2q').textContent = Number.isFinite(fit.r2sq) ? fit.r2sq.toFixed(4) : '—';
    $('kin_pts').textContent = fit.count + ' / ' + pts.length;
    const dn = Math.abs(fit.n - 0.5);
    if (state.mode === 'random' && state.neighborhood === 4 && state.T >= critT()) {
      st.textContent = 'вище T꜀ домени не ростуть — степеневого закону немає'; st.className = 'kin-fit-status';
    } else if (fit.n < 0.1) {
      st.textContent = 'росту немає: розмір зерна майже сталий'; st.className = 'kin-fit-status';
    } else if (dn <= 0.05) {
      st.textContent = 'узгоджується з t^(1/2)'; st.className = 'kin-fit-status ok';
    } else if (dn <= 0.15) {
      st.textContent = fit.n < 0.5 ? 'близько до t^(1/2), ріст дещо повільніший' : 'близько до t^(1/2)'; st.className = 'kin-fit-status warn';
    } else {
      st.textContent = 'відрізняється від t^(1/2)'; st.className = 'kin-fit-status bad';
    }
  } else {
    $('kin_n').textContent  = '—';
    $('kin_A').textContent  = '—';
    $('kin_r2').textContent = '—';
    $('kin_K').textContent = '—';
    $('kin_r2q').textContent = '—';
    $('kin_pts').textContent = fit ? '0 / ' + pts.length : '0';
    st.textContent = fit && fit.insufficient
      ? 'мало точок у вікні фіту (потрібно ≥ 8)'
      : 'мало точок для фіту';
    st.className = 'kin-fit-status';
  }

  if (pts.length < 2) return;

  // Межі осей по ВСІХ точках
  let xMin = pts[0][0], xMax = pts[0][0];
  let yMin = pts[0][1], yMax = pts[0][1];
  for (const [x, y] of pts) {
    if (x < xMin) xMin = x; if (x > xMax) xMax = x;
    if (y < yMin) yMin = y; if (y > yMax) yMax = y;
  }
  const xPad = (xMax - xMin) * 0.04 + 0.05;
  const yPad = (yMax - yMin) * 0.08 + 0.05;
  xMin -= xPad; xMax += xPad; yMin -= yPad; yMax += yPad;

  const pL=52*dpr, pR=18*dpr, pT=14*dpr, pB=32*dpr;
  const iW=W-pL-pR, iH=H-pT-pB;
  const xRange = Math.max(1e-9, xMax - xMin);
  const yRange = Math.max(1e-9, yMax - yMin);

  // Допоміжна функція координат
  const toPx = (lx, ly) => [
    pL + iW * (lx - xMin) / xRange,
    H - pB - iH * (ly - yMin) / yRange
  ];

  // === Осі ===
  ctx.strokeStyle = cssv('--line'); ctx.lineWidth = 1*dpr;
  ctx.beginPath(); ctx.moveTo(pL,pT); ctx.lineTo(pL,H-pB); ctx.lineTo(W-pR,H-pB); ctx.stroke();

  ctx.font = `${10*dpr}px Inter,sans-serif`;
  ctx.textAlign='right'; ctx.textBaseline='middle';
  for (let i=0;i<=4;i++) {
    const y = H-pB - iH*i/4;
    ctx.strokeStyle = cssv('--line'); ctx.lineWidth = 0.5*dpr;
    ctx.beginPath(); ctx.moveTo(pL,y); ctx.lineTo(W-pR,y); ctx.stroke();
    ctx.fillStyle = cssv('--text-mute');
    const val = yMin + (yMax-yMin)*i/4;
    ctx.fillText('10^' + val.toFixed(1), pL - 6*dpr, y);
  }
  ctx.textAlign='center'; ctx.textBaseline='top';
  for (let i=0;i<=4;i++) {
    const x = pL + iW*i/4;
    ctx.fillStyle = cssv('--text-mute');
    const val = xMin + (xMax-xMin)*i/4;
    ctx.fillText('10^' + val.toFixed(1), x, H-pB + 4*dpr);
  }

  ctx.fillStyle = cssv('--text-dim'); ctx.font = `${9*dpr}px Inter,sans-serif`;
  ctx.textAlign='right'; ctx.textBaseline='bottom';
  ctx.fillText('log t', W-pR, H-2*dpr);
  ctx.save(); ctx.translate(12*dpr, (H+pT)/2); ctx.rotate(-Math.PI/2);
  ctx.textAlign='center'; ctx.fillText('log L̄', 0, 0); ctx.restore();

  // === Лінія transient cutoff (вертикальна) ===
  if (fit && fit.t_min) {
    const xCutoff = Math.log10(fit.t_min);
    if (xCutoff >= xMin && xCutoff <= xMax) {
      const [pxCut] = toPx(xCutoff, yMin);
      ctx.save();
      ctx.strokeStyle = cssv('--text-dim'); ctx.lineWidth = 0.8*dpr;
      ctx.setLineDash([3*dpr, 4*dpr]); ctx.globalAlpha = 0.6;
      ctx.beginPath(); ctx.moveTo(pxCut, pT); ctx.lineTo(pxCut, H-pB); ctx.stroke();
      ctx.restore();
      // Підпис
      ctx.save();
      ctx.fillStyle = cssv('--text-mute'); ctx.font = `${9*dpr}px Inter,sans-serif`;
      ctx.textAlign='left'; ctx.textBaseline='top';
      ctx.globalAlpha = 0.85;
      if (!window.LAB_EXPORT) ctx.fillText(`перехідний етап < ${fit.t_min} MCS`, pxCut + 4*dpr, pT + 2*dpr);
      ctx.restore();
    }
  }

  // === Точки даних: transient — сірі, fit — фіолетові ===
  const fitSet = new Set();
  if (fit && fit.fitPoints) {
    for (const p of fit.fitPoints) fitSet.add(p);
  }
  // Спочатку transient (сірі, менші)
  ctx.fillStyle = cssv('--text-dim');
  ctx.globalAlpha = 0.5;
  for (const p of pts) {
    if (fitSet.has(p)) continue;
    const [lx, ly] = p;
    const [px, py] = toPx(lx, ly);
    ctx.beginPath(); ctx.arc(px, py, 1.4*dpr, 0, Math.PI*2); ctx.fill();
  }
  ctx.globalAlpha = 1;
  // Тепер fit-точки (акцент)
  ctx.fillStyle = cssv('--c-L');
  if (fit && fit.fitPoints) {
    for (const [lx, ly] of fit.fitPoints) {
      const [px, py] = toPx(lx, ly);
      ctx.beginPath(); ctx.arc(px, py, 1.8*dpr, 0, Math.PI*2); ctx.fill();
    }
  }

  // === Лінія фіту в межах фіт-точок + довірча смуга ===
  if (fit && !fit.insufficient && fit.fitPoints.length > 0) {
    const fpts = fit.fitPoints;
    const xL = fpts[0][0];                    // початок фіту = t_min
    const xR = fpts[fpts.length-1][0];        // кінець фіту = поточний t
    const yL = Math.log10(fit.A) + fit.n * xL;
    const yR = Math.log10(fit.A) + fit.n * xR;

    // Довірча смуга (n ± CI) — поверх всього діапазону
    const ci = fit.n_ci || 0;
    if (ci > 0) {
      ctx.save();
      ctx.fillStyle = cssv('--c-S');
      ctx.globalAlpha = 0.15;
      const yLhi = Math.log10(fit.A) + (fit.n + ci) * xL;
      const yLlo = Math.log10(fit.A) + (fit.n - ci) * xL;
      const yRhi = Math.log10(fit.A) + (fit.n + ci) * xR;
      const yRlo = Math.log10(fit.A) + (fit.n - ci) * xR;
      const [px1, py1] = toPx(xL, yLhi);
      const [px2, py2] = toPx(xR, yRhi);
      const [px3, py3] = toPx(xR, yRlo);
      const [px4, py4] = toPx(xL, yLlo);
      ctx.beginPath();
      ctx.moveTo(px1, py1); ctx.lineTo(px2, py2);
      ctx.lineTo(px3, py3); ctx.lineTo(px4, py4); ctx.closePath();
      ctx.fill();
      ctx.restore();
    }

    // Центральна лінія фіту
    const [xpL, ypL] = toPx(xL, yL);
    const [xpR, ypR] = toPx(xR, yR);
    ctx.save();
    ctx.strokeStyle = cssv('--c-S'); ctx.lineWidth = 1.8*dpr;
    ctx.setLineDash([5*dpr, 4*dpr]);
    ctx.beginPath(); ctx.moveTo(xpL, ypL); ctx.lineTo(xpR, ypR); ctx.stroke();
    ctx.restore();

    // Теоретична n = 0.5 для порівняння (через середину)
    const midX = (xMin + xMax) / 2;
    const midY = Math.log10(fit.A) + fit.n * midX;
    const intercept05 = midY - 0.5 * midX;
    const yt_L = intercept05 + 0.5 * xMin;
    const yt_R = intercept05 + 0.5 * xMax;
    const [, ypTL] = toPx(xMin, yt_L);
    const [, ypTR] = toPx(xMax, yt_R);
    ctx.save();
    ctx.strokeStyle = cssv('--text-dim'); ctx.lineWidth = 1*dpr;
    ctx.setLineDash([2*dpr, 4*dpr]); ctx.globalAlpha = 0.55;
    ctx.beginPath(); ctx.moveTo(pL, ypTL); ctx.lineTo(W-pR, ypTR); ctx.stroke();
    ctx.restore();
    ctx.save();
    ctx.fillStyle = cssv('--text-dim'); ctx.font = `${9*dpr}px Inter,sans-serif`;
    ctx.textAlign='right'; ctx.textBaseline='bottom';
    ctx.globalAlpha = 0.7;
    ctx.fillText('n = 0.5', W-pR - 4*dpr, ypTR - 2*dpr);
    ctx.restore();
  }
}


/* ============================================================
   SCRUBBER
   ============================================================ */
const scrubberEl    = $('scrubberEl');
const scrubberTrack = $('scrubberTrack');
const scrubberFill  = $('scrubberFill');
const scrubberThumb = $('scrubberThumb');
const scrubberTime  = $('scrubberTime');
const scrubberBackBtn = $('scrubberBackBtn');
let scrubberDragging = false;

function updateScrubberUI() {
  const tMax = state.sim_time;

  if (tMax === 0 || state.snapshotTimes.length === 0) {
    scrubberFill.style.width = '0%';
    scrubberThumb.style.left = '0%';
    scrubberTime.innerHTML = '<span class="live">live</span>';
    scrubberBackBtn.hidden = true;
    return;
  }

  if (state.scrub_index !== null) {
    const idx = Math.max(0, Math.min(state.scrub_index, state.snapshotTimes.length - 1));
    const t = state.snapshotTimes[idx];
    const pct = (t / tMax) * 100;
    scrubberFill.style.width = pct + '%';
    scrubberThumb.style.left = pct + '%';
    scrubberTime.textContent = `t = ${t.toFixed(1)} MCS`;
    scrubberBackBtn.hidden = false;
  } else {
    scrubberFill.style.width = '100%';
    scrubberThumb.style.left = '100%';
    scrubberTime.innerHTML = '<span class="live">live</span>';
    scrubberBackBtn.hidden = true;
  }
}

function pointerXToIdx(clientX) {
  const rect = scrubberTrack.getBoundingClientRect();
  const frac = Math.max(0, Math.min(1, (clientX - rect.left) / rect.width));
  const st = state.snapshotTimes;
  const len = st.length;
  if (len === 0) return 0;

  // frac → реальний час [0, sim_time]
  const tTarget = frac * state.sim_time;

  if (tTarget <= st[0]) return 0;
  if (tTarget >= st[len - 1]) return len - 1;

  // бінарний пошук найближчого snapshot
  let lo = 0, hi = len - 1;
  while (hi - lo > 1) {
    const mid = (lo + hi) >> 1;
    if (st[mid] <= tTarget) lo = mid; else hi = mid;
  }
  return (tTarget - st[lo]) < (st[hi] - tTarget) ? lo : hi;
}

function startScrub(clientX) {
  if (state.snapshotTimes.length < 2) return;
  scrubberDragging = true;
  scrubberEl.classList.add('scrubbing');
  if (state.running) { forceSnapshot(); state.running = false; updateStatusPill(); }
  doScrub(clientX);
}

function doScrub(clientX) {
  state.scrub_index = pointerXToIdx(clientX);
  updateScrubberUI();
  state.hover_index = null;            // маркер моменту графіки малюють самі, за часом знімка
  updateStatsPanel();
  redrawAll();
}

function endScrub() {
  scrubberDragging = false;
  scrubberEl.classList.remove('scrubbing');
}

function exitScrubMode() {
  state.scrub_index = null;
  state.hover_index = null;
  updateScrubberUI();
  updateStatsPanel();
  redrawAll();
}

scrubberTrack.addEventListener('mousedown', e => { e.preventDefault(); startScrub(e.clientX); });
scrubberTrack.addEventListener('touchstart', e => { e.preventDefault(); if(e.touches.length) startScrub(e.touches[0].clientX); }, {passive:false});
window.addEventListener('mousemove', e => { if(scrubberDragging) doScrub(e.clientX); });
window.addEventListener('touchmove', e => { if(scrubberDragging && e.touches.length) doScrub(e.touches[0].clientX); }, {passive:true});
window.addEventListener('mouseup', endScrub);
window.addEventListener('touchend', endScrub);
scrubberBackBtn.addEventListener('click', exitScrubMode);

/* ============================================================
   CROSSHAIR
   ============================================================ */
function xToHistIdx(canvas, clientX) {
  const dpr = window.devicePixelRatio||1;
  const rect = canvas.getBoundingClientRect();
  const pL = 52*dpr, pR = 18*dpr;
  const W = canvas.width;
  const fx = (clientX - rect.left) / rect.width * W;
  if (fx < pL || fx > W-pR) return null;
  const h = state.history.t;
  if (!h || h.length < 2) return null;
  // frac → час [0, sim_time]
  const frac = (fx - pL) / (W - pL - pR);
  const tTarget = frac * Math.max(state.sim_time, h[h.length-1]);
  if (tTarget <= h[0]) return 0;
  if (tTarget >= h[h.length-1]) return h.length - 1;
  let lo = 0, hi = h.length - 1;
  while (hi - lo > 1) {
    const mid = (lo + hi) >> 1;
    if (h[mid] <= tTarget) lo = mid; else hi = mid;
  }
  return (tTarget - h[lo]) < (h[hi] - tTarget) ? lo : hi;
}

function showCrosshair(idx, cx, cy) {
  if (scrubberDragging) return; // не конфліктуємо
  const h = state.history, gh = state.grainHistory;
  const t = h.t[idx] || 0;
  const Lv = gh.L[Math.min(idx, gh.L.length-1)] || 0;
  crosshairEl.innerHTML = `
    <div class="ct-time">t = ${t.toFixed(1)} MCS</div>
    <div class="ct-row"><span class="ct-key">E</span><span class="ct-val">${(h.E[idx]||0).toFixed(4)}</span></div>
    <div class="ct-row"><span class="ct-key">B</span><span class="ct-val">${(h.B[idx]||0).toFixed(4)}</span></div>
    <div class="ct-row"><span class="ct-key">S</span><span class="ct-val">${(h.S[idx]||0).toFixed(4)}</span></div>
    <div class="ct-row"><span class="ct-key">m</span><span class="ct-val">${(h.m[idx]||0).toFixed(4)}</span></div>
    <div class="ct-row"><span class="ct-key">L̄</span><span class="ct-val">${Lv.toFixed(1)} кл</span></div>
  `;
  let left = cx+16, top = cy+16;
  crosshairEl.classList.add('visible');
  const r = crosshairEl.getBoundingClientRect();
  if (left+r.width>window.innerWidth-8)  left = cx-r.width-16;
  if (top+r.height>window.innerHeight-8) top  = cy-r.height-16;
  crosshairEl.style.left = left+'px';
  crosshairEl.style.top  = top+'px';
}

function hideCrosshair() {
  if (state.scrub_index !== null) return; // не ховаємо при скрабі
  state.hover_index = null;
  crosshairEl.classList.remove('visible');
  drawObsGraph(); drawGrainGraph();
}

[obsCanvas, grainCanvas].forEach(canvas => {
  let raf = null;
  canvas.addEventListener('mousemove', e => {
    if (scrubberDragging) return;
    if (raf) return;
    raf = requestAnimationFrame(() => {
      raf = null;
      const i = xToHistIdx(canvas, e.clientX);
      if (i === null) { hideCrosshair(); return; }
      state.hover_index = i;
      showCrosshair(i, e.clientX, e.clientY);
      drawObsGraph(); drawGrainGraph();
    });
  });
  canvas.addEventListener('mouseleave', hideCrosshair);
});

/* ============================================================
   UI UPDATE
   ============================================================ */
function updateStatusPill() {
  $('statusPill').classList.toggle('running', state.running);
  $('statusLabel').textContent = state.running ? 'RUN' : 'PAUSE';
}

/* Після «Старт» розмір, q, T, зародки, сценарій, режим, сусіди й початок
   заблоковані; розблоковує їх лише «Скинути» (пауза — ні).
   Швидкість часу і перемикачі вигляду доступні завжди. */
const LOCKABLE = ['L', 'q', 'T', 'seeds'];
const LOCK_REASON = 'Змінюється лише до старту. Натисніть «Скинути».';
function setParamsLocked(locked) {
  state.paramsLocked = locked;
  syncControls();
}

function critT() { return 1 / Math.log(1 + Math.sqrt(state.q)); }
function fmtT() {
  let s = state.T.toFixed(2);
  if (state.mode === 'random' && state.neighborhood === 4)
    s += ' · T/T꜀ = ' + (state.T / critT()).toFixed(2);
  return s;
}

/* Приводить повзунки, підписи й списки у відповідність до state. */
function syncControls() {
  $('L_slider').value = state.L;         $('L_val').textContent = state.L;
  $('q_slider').value = state.q;         $('q_val').textContent = state.q;
  $('T_slider').value = state.T;         $('T_val').textContent = fmtT();
  $('seeds_slider').value = state.seeds; $('seeds_val').textContent = state.seeds;
  $('mcsSlider').value = state.mcsIdx;   $('mcsVal').textContent = MCS_MULT[state.mcsIdx] + '×';
  if (scenDropdown)  scenDropdown.setValue(state.scen);
  if (modeDropdown)  modeDropdown.setValue(state.mode);
  if (neighDropdown) neighDropdown.setValue(String(state.neighborhood));
  if (initDropdown)  initDropdown.setValue(state.init);

  const locked = state.paramsLocked;
  for (const k of LOCKABLE) {
    const sl = $(k + '_slider'), blk = $('blk_' + k);
    const na = (k === 'seeds' && state.init !== 'seeds');   // зародки діють лише для старту Вороного
    sl.disabled = locked || na;
    blk.classList.toggle('is-locked', locked || na);
    blk.title = locked ? LOCK_REASON : (na ? 'Діє лише для старту «Полікристал (Вороной)».' : '');
  }
  for (const d of [scenDropdown, modeDropdown, neighDropdown, initDropdown]) if (d) {
    d.setDisabled(locked);
    d.element.title = locked ? LOCK_REASON : '';
  }
}

function warnSeeds(anchor) {
  if (state.init === 'seeds' && state.seeds > state.q && window.labToast)
    labToast(anchor, 'Зародків більше, ніж станів q: сусідні зерна з однаковим станом зіллються', 4000);
}

/* ============================================================
   ГОЛОВНИЙ ЦИКЛ
   ============================================================ */
function loop(now) {
  requestAnimationFrame(loop);
  const interval = 1000 / state.fps;
  if (now - state.lastFrameTime < interval) return;
  state.lastFrameTime = now;

  if (state.running && state.scrub_index === null) {
    mcStep();
    measure();
    const why = stopReasonNow();
    if (why) { forceSnapshot(); state.running = false; state.stopReason = why; updateStatusPill(); showDone(why); }
    updateScrubberUI();
    redrawAll();
  } else if (!state.running && state.scrub_index === null) {
    if (state.needsRedraw) { redrawAll(); state.needsRedraw = false; }
  }
}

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
   ЕКСПОРТ CSV
   ============================================================ */
function exportCSV() {
  const h = state.history, gh = state.grainHistory;
  const meta = `# model 1.5 Potts: mode=${state.mode === 'neighbor' ? 'grain_growth' : 'thermal'}, neighbors=${state.neighborhood}, init=${state.init}, L=${state.L}, q=${state.q}, T=${state.T} (J/kB)` +
    (state.init === 'seeds' ? `, seeds=${state.seeds}` : '') +
    `, time in MCS (1 MCS = L^2 attempts), E per site in J, Lbar in cells, every ${state.histStride === 1 ? '' : state.histStride + '-th '}measurement recorded\n`;
  const rows = h.t.map((t, i) => [
    t, h.E[i], h.B[i], h.S[i], h.m[i],
    gh.L[Math.min(i, gh.L.length-1)] || 0
  ].map(v => (+v).toPrecision(6)).join(','));
  const blob = new Blob([meta + 't,E_per_site,B,S_norm,m,Lbar\n' + rows.join('\n') + '\n'], {type:'text/csv'});
  const a = document.createElement('a');
  a.download = `potts_L${state.L}_q${state.q}.csv`;
  a.href = URL.createObjectURL(blob);
  a.click(); setTimeout(() => URL.revokeObjectURL(a.href), 1000);
}

/* ============================================================
   BIND UI
   ============================================================ */
function bindUI() {
  document.querySelectorAll('.top-nav button[data-page]').forEach(b =>
    b.addEventListener('click', () => switchPage(b.dataset.page))
  );

  $('startBtn').addEventListener('click', () => {
    if (state.stopReason === 'frozen') {              // евристична зупинка — можна йти далі
      state.stopReason = ''; state.noFrozenStop = true; hideDone();   // далі — без цієї автозупинки
    } else if (state.stopReason) {
      if (window.labToast) labToast($('startBtn'), 'Дослід завершено — натисніть «Скинути»');
      return;
    }
    if (state.scrub_index !== null) exitScrubMode();
    state.running = true; setParamsLocked(true); updateStatusPill();
  });
  $('pauseBtn').addEventListener('click', () => {
    if (state.running) forceSnapshot();
    state.running = false; state.needsRedraw = true; updateStatusPill(); updateScrubberUI();
  });
  $('resetBtn').addEventListener('click', () => { state.running = false; setParamsLocked(false); doReset(); });
  $('csvBtn').addEventListener('click', exportCSV);
  $('doneStrip').addEventListener('click', e => { if (e.target.closest('.done-close')) hideDone(); });

  document.querySelectorAll('#viewToggle button').forEach(b =>
    b.addEventListener('click', () => {
      document.querySelectorAll('#viewToggle button').forEach(x => x.classList.remove('active'));
      b.classList.add('active');
      state.smoothView = b.dataset.view === 'smooth';
      drawLattice();
    })
  );

  document.querySelectorAll('#grainToggle button').forEach(b =>
    b.addEventListener('click', () => {
      document.querySelectorAll('#grainToggle button').forEach(x => x.classList.remove('active'));
      b.classList.add('active');
      state.grainView = b.dataset.gv;
      drawGrainGraph();
    })
  );
  $('toggleBoundariesBtn').addEventListener('click', () => {
    state.showBoundaries = !state.showBoundaries;
    $('toggleBoundariesBtn').textContent = 'межі: ' + (state.showBoundaries ? 'on' : 'off');
    $('toggleBoundariesBtn').classList.toggle('active-state', state.showBoundaries);
    drawLattice();
  });

  $('pngBtn').addEventListener('click', () => {
    const a = document.createElement('a');
    const tShown = state.scrub_index !== null ? state.snapshotTimes[state.scrub_index] : state.sim_time;
    a.download = `potts_${state.L}x${state.L}_q${state.q}_t${Math.round(tShown)}.png`;
    a.href = window.labExportShot ? labExportShot(latticeCanvas, redrawAll) : latticeCanvas.toDataURL(); a.click();
  });
  $('pngObsBtn').addEventListener('click', () => {
    const a = document.createElement('a'); a.download = 'potts_obs.png';
    a.href = window.labExportShot ? labExportShot(obsCanvas, redrawAll) : obsCanvas.toDataURL(); a.click();
  });
  $('pngGrainBtn').addEventListener('click', () => {
    const a = document.createElement('a'); a.download = 'potts_grain.png';
    a.href = window.labExportShot ? labExportShot(grainCanvas, redrawAll) : grainCanvas.toDataURL(); a.click();
  });
  $('pngKinBtn').addEventListener('click', () => {
    const a = document.createElement('a'); a.download = 'potts_kinetics.png';
    a.href = window.labExportShot ? labExportShot($('kinGraph'), redrawAll) : $('kinGraph').toDataURL(); a.click();
  });

  // T і швидкість часу — без перезапуску; L, q, зародки — починають дослід заново
  $('T_slider').addEventListener('input', () => {
    state.T = +$('T_slider').value; $('T_val').textContent = fmtT(); toCustom();
  });
  $('mcsSlider').addEventListener('input', () => {
    state.mcsIdx = +$('mcsSlider').value;
    state.mcsPerFrame = MCS_MULT[state.mcsIdx] * MCS_BASE;
    $('mcsVal').textContent = MCS_MULT[state.mcsIdx] + '×';
  });
  [['L', 'L_slider', 'L_val'], ['q', 'q_slider', 'q_val'], ['seeds', 'seeds_slider', 'seeds_val']].forEach(([key, id, vid]) => {
    $(id).addEventListener('input', () => { $(vid).textContent = $(id).value; });
    $(id).addEventListener('change', () => {
      if (state.paramsLocked) return;
      state[key] = +$(id).value; toCustom(); syncControls(); doReset();
      if (key !== 'L') warnSeeds($(id));
    });
  });

  attachInfoTooltips();

  window.addEventListener('resize', () => redrawAll());
}


/* ============================================================
   СТАРТ
   ============================================================ */
bindUI();
mountDropdowns();
applyScenario(state.scen);
setupDocsToc();
requestAnimationFrame(loop);
