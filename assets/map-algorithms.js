/* map-algorithms.js
   The "Algorithms" section at the bottom of terrain.html: how the map generator works,
   step by step, with simple pictures and formulas (RU / EN / DE). Shown to every
   reader, always folded when the page loads; the text is built when it is opened.
*/
(function () {
  'use strict';

  const host = document.getElementById('algos');
  if (!host) return;
  const body = host.querySelector('.algos__body');

  const lang = () => (window.I18n && I18n.lang) || 'ru';
  const esc = (s) => String(s).replace(/[&<>"]/g, (c) => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' }[c]));

  // ---------- Pictures (SVG, the same in every language; labels passed in) ----------
  const GOLD = '#d6b25c', INK = 'rgba(233,231,255,.75)', FAINT = 'rgba(233,231,255,.35)';
  const BLUE = '#5f9fd6', RED = '#d0705a', SAND = '#d8c38f', GREEN = '#5d8f5a';

  function marker(id, color) {
    return `<marker id="${id}" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="6" markerHeight="6" orient="auto-start-reverse"><path d="M0 0 L10 5 L0 10 z" fill="${color}"/></marker>`;
  }
  function arrow(x1, y1, x2, y2, id, color, w = 1.6) {
    return `<line x1="${x1}" y1="${y1}" x2="${x2}" y2="${y2}" stroke="${color}" stroke-width="${w}" marker-end="url(#${id})"/>`;
  }

  // wind belts and the three cells of each hemisphere
  function svgWind(L) {
    const rows = [[10, '90°'], [45, '60°'], [80, '30°'], [115, '0°'], [150, '30°'], [185, '60°'], [220, '90°']];
    let s = `<svg class="alg-svg" viewBox="0 0 340 230" role="img" aria-label="${esc(L.wind)}"><defs>${marker('aw1', GOLD)}${marker('aw2', FAINT)}</defs>`;
    for (const [y, t] of rows) {
      s += `<line x1="40" x2="220" y1="${y}" y2="${y}" stroke="${FAINT}" stroke-dasharray="2 4"/>`;
      s += `<text x="4" y="${y + 4}" class="alg-t">${t}</text>`;
    }
    // belts: polar easterlies, westerlies, trades (north), then mirrored
    const belts = [[27, -1, 0.3], [62, 1, -0.3], [97, -1, 0.35], [133, -1, -0.35], [168, 1, 0.3], [203, -1, -0.3]];
    for (const [y, dir, dy] of belts) {
      for (let x = 60; x < 210; x += 50) {
        const x1 = dir > 0 ? x : x + 34, x2 = dir > 0 ? x + 34 : x;
        s += arrow(x1, y - dy * 12, x2, y + dy * 12, 'aw1', GOLD);
      }
    }
    // cells: loops on the right
    const cells = [[10, 45], [45, 80], [80, 115], [115, 150], [150, 185], [185, 220]];
    cells.forEach(([a, b], k) => {
      const cy = (a + b) / 2;
      s += `<ellipse cx="290" cy="${cy}" rx="40" ry="${(b - a) / 2 - 4}" fill="none" stroke="${FAINT}"/>`;
      s += `<text x="290" y="${cy + 4}" class="alg-t" text-anchor="middle">${[L.polar, L.ferrel, L.hadley][k < 3 ? k : 5 - k]}</text>`;
    });
    s += `<text x="130" y="77" class="alg-t alg-t--gold" text-anchor="middle">${esc(L.calm)}</text><text x="130" y="147" class="alg-t alg-t--gold" text-anchor="middle">${esc(L.calm)}</text>`;
    return s + '</svg>';
  }

  // wind over a mountain: rain on the windward side, dry behind
  function svgShadow(L) {
    let s = `<svg class="alg-svg" viewBox="0 0 340 150" role="img" aria-label="${esc(L.shadow)}"><defs>${marker('as1', GOLD)}</defs>`;
    s += `<rect x="0" y="118" width="70" height="32" fill="${BLUE}" opacity=".55"/>`;
    s += `<path d="M70 120 L120 104 L170 34 L200 70 L235 108 L340 116 L340 150 L70 150 Z" fill="${GREEN}" opacity=".75"/>`;
    s += `<path d="M200 70 L235 108 L340 116 L340 150 L200 150 Z" fill="${SAND}" opacity=".8"/>`;
    s += arrow(10, 100, 95, 92, 'as1', GOLD) + arrow(110, 86, 150, 40, 'as1', GOLD) + arrow(190, 22, 300, 80, 'as1', GOLD);
    s += `<ellipse cx="128" cy="40" rx="30" ry="13" fill="${INK}" opacity=".55"/><ellipse cx="150" cy="30" rx="22" ry="11" fill="${INK}" opacity=".55"/>`;
    for (let x = 108; x < 160; x += 9) s += `<line x1="${x}" y1="56" x2="${x - 4}" y2="${70 + (x % 3) * 4}" stroke="${BLUE}" stroke-width="1.5"/>`;
    s += `<text x="20" y="140" class="alg-t">${esc(L.sea)}</text><text x="104" y="140" class="alg-t">${esc(L.wet)}</text><text x="262" y="140" class="alg-t">${esc(L.dry)}</text>`;
    return s + '</svg>';
  }

  // a gyre in an ocean basin: slow drift inside, a narrow fast current along the west
  function svgGyre(L) {
    let s = `<svg class="alg-svg" viewBox="0 0 340 194" role="img" aria-label="${esc(L.gyre)}"><defs>${marker('ag1', INK)}${marker('ag2', RED)}${marker('ag3', BLUE)}${marker('ag4', GOLD)}</defs>`;
    s += `<rect x="0" y="20" width="26" height="160" fill="${GREEN}" opacity=".6"/><rect x="314" y="20" width="26" height="160" fill="${GREEN}" opacity=".6"/>`;
    s += `<rect x="26" y="20" width="288" height="160" fill="${BLUE}" opacity=".18"/>`;
    // winds above
    s += arrow(40, 10, 100, 10, 'ag4', GOLD) + arrow(240, 10, 300, 10, 'ag4', GOLD);
    s += `<text x="170" y="14" class="alg-t alg-t--gold" text-anchor="middle">${esc(L.westerlies)}</text>`;
    // the gyre
    s += arrow(40, 160, 40, 46, 'ag2', RED, 3.2);
    s += arrow(56, 36, 290, 36, 'ag1', INK);
    for (let x = 110; x <= 290; x += 60) s += arrow(x, 60, x - 10, 150, 'ag3', BLUE, 1.3);
    s += arrow(290, 165, 60, 165, 'ag1', INK);
    s += `<text x="48" y="104" class="alg-t" fill="${RED}" style="fill:${RED}">${esc(L.wbc)}</text>`;
    s += `<text x="160" y="110" class="alg-t">${esc(L.drift)}</text>`;
    s += `<text x="306" y="54" class="alg-t" text-anchor="end" style="fill:${BLUE}">${esc(L.cold)}</text>`;
    s += `<text x="170" y="188" class="alg-t alg-t--gold" text-anchor="middle">${esc(L.trades)}</text>`;
    return s + '</svg>';
  }

  // D8: water goes to the lowest of the 8 neighbours
  function svgD8(L) {
    const hs = [[7, 6, 6], [6, 5, 3], [5, 4, 2]];
    let s = `<svg class="alg-svg alg-svg--small" viewBox="0 0 330 130" role="img" aria-label="${esc(L.d8)}"><defs>${marker('ad1', BLUE)}</defs>`;
    for (let r = 0; r < 3; r++) {
      for (let c = 0; c < 3; c++) {
        const x = 10 + c * 38, y = 10 + r * 38;
        s += `<rect x="${x}" y="${y}" width="36" height="36" fill="rgba(233,231,255,${0.04 + hs[r][c] * 0.025})" stroke="${FAINT}"/>`;
        s += `<text x="${x + 18}" y="${y + 23}" class="alg-t" text-anchor="middle">${hs[r][c]}</text>`;
      }
    }
    s += arrow(66, 66, 98, 98, 'ad1', BLUE, 2.5);
    // a river made of such steps, then smoothed
    s += `<path d="M150 20 L170 34 L182 30 L196 50 L214 54 L222 76 L246 84 L262 104 L300 112" fill="none" stroke="${FAINT}" stroke-dasharray="3 3"/>`;
    s += `<path d="M150 20 C162 30 176 26 188 38 S210 56 218 66 S238 84 252 92 S280 112 300 112" fill="none" stroke="${BLUE}" stroke-width="2.5"/>`;
    s += `<text x="160" y="124" class="alg-t">${esc(L.smooth)}</text>`;
    return s + '</svg>';
  }

  // the zone table: moisture across, temperature up (thresholds as in biomeId, deserts 35%)
  function svgZones(L) {
    const TM = window.TerrainMap;
    const col = (id) => {
      const c = TM && TM.biomeColors && TM.biomeColors[id];
      return c ? `rgb(${c[0]},${c[1]},${c[2]})` : '#777';
    };
    const name = (id) => (window.I18n ? I18n.t('biome.' + id) : String(id));
    const W = 300, H = 220, X0 = 34, Y0 = 8;
    const k = 0.35 * 0.35, dc = 0.18 + 0.18 * k, sc = 0.36 + 0.12 * k, sh = sc + 0.1;
    const X = (m) => X0 + m * W, Y = (t) => Y0 + (1 - t) * H;
    // numbers in the chart, names in a list under it (the names do not fit the cells)
    const order = [];
    const num = (id) => { let k = order.indexOf(id); if (k < 0) { order.push(id); k = order.length - 1; } return k + 1; };
    const R = (m1, m2, t1, t2, id, label) => {
      let r = `<rect x="${X(m1).toFixed(1)}" y="${Y(t2).toFixed(1)}" width="${(X(m2) - X(m1)).toFixed(1)}" height="${(Y(t1) - Y(t2)).toFixed(1)}" fill="${col(id)}"/>`;
      if (label) r += `<text x="${((X(m1) + X(m2)) / 2).toFixed(1)}" y="${((Y(t1) + Y(t2)) / 2 + 4).toFixed(1)}" class="alg-z" text-anchor="middle">${num(id)}</text>`;
      return r;
    };
    let s = `<svg class="alg-svg" viewBox="0 0 345 262" role="img" aria-label="${esc(L.zones)}">`;
    s += R(0, dc, 0.56, 1, 1, 1) + R(dc, sc, 0.56, 1, 3, 1) + R(sc, sh, 0.45, 1, 12, 1) + R(sh, 0.68, 0.56, 1, 8, 1) + R(0.68, 1, 0.56, 1, 10, 1);
    s += R(0, dc, 0.34, 0.56, 2, 1) + R(dc, sc, 0.34, 0.56, 7, 1) + R(sc, sh, 0.34, 0.45, 7, 0) + R(sh, 0.68, 0.42, 0.56, 9, 1) + R(0.68, 1, 0.42, 0.56, 11, 1);
    s += R(sh, 1, 0.34, 0.42, 4, 0) + R(0.28, 1, 0.2, 0.34, 4, 1) + R(0, 0.28, 0.2, 0.34, 5, 0) + R(0, 1, 0.12, 0.2, 5, 1) + R(0, 1, 0, 0.12, 6, 1);
    s += `<rect x="${X0}" y="${Y0}" width="${W}" height="${H}" fill="none" stroke="${FAINT}"/>`;
    s += `<text x="${X0}" y="${Y0 + H + 16}" class="alg-t">0</text><text x="${X0 + W}" y="${Y0 + H + 16}" class="alg-t" text-anchor="end">1</text>`;
    s += `<text x="${X0 + W / 2}" y="${Y0 + H + 30}" class="alg-t" text-anchor="middle">${esc(L.moist)}</text>`;
    s += `<text transform="translate(14,${Y0 + H / 2}) rotate(-90)" class="alg-t" text-anchor="middle">${esc(L.temp)}</text>`;
    s += '</svg>';
    return s + '<ol class="alg-zlist">' + order.map((id) => `<li><span style="background:${col(id)}"></span>${esc(name(id))}</li>`).join('') + '</ol>';
  }

  // ---------- Texts ----------
  const F = (s) => `<div class="alg-f">${s}</div>`;

  const TEXT = {
    ru: {
      L: {
        wind: 'Пояса ветров', polar: 'полярная', ferrel: 'Феррела', hadley: 'Хэдли', calm: 'штиль, сухо',
        shadow: 'Дождевая тень', sea: 'море', wet: 'дождь', dry: 'сухо',
        gyre: 'Круговорот в океане', westerlies: 'западные ветра', trades: 'пассаты', wbc: 'быстрое тёплое', drift: 'медленный дрейф', cold: 'холодное',
        d8: 'Сток воды', smooth: 'ступеньки → плавная река',
        zones: 'Таблица зон', moist: 'влажность →', temp: 'тепло →',
      },
      intro: 'Как генератор строит мир: от случайных чисел до природных зон. Всё считается в браузере за несколько секунд, готовых карт нет. Одно и то же зерно всегда даёт тот же мир, потому что все случайности берутся из генератора чисел, запущенного этим зерном.',
      order: 'Порядок шагов: высоты → плиты и горы → эрозия → температура → ветер → течения → дожди → реки и озёра → природные зоны → рисунок → подробный вид при приближении.',
      s: [
        ['Шум: из чего сделаны формы', `
          <p>Почти всё на карте начинается с <b>шума</b>: в узлах сетки лежат случайные числа, а между узлами значения плавно перетекают. Один слой шума — это ровные холмы одного размера. Если сложить несколько слоёв, каждый вдвое мельче и вдвое слабее предыдущего, получатся и материки, и бухты, и камешки (это называется фрактальный шум, fBm):</p>
          ${F('f(p) = Σ<sub>k</sub> g<sup>k</sup> · шум(2<sup>k</sup>·p), &nbsp; g ≈ 0,5')}
          <p>Сетка шума повторяется по ширине карты, поэтому восточный край совпадает с западным: мир замкнут в кольцо, как настоящая планета. Перед тем как взять значение, координаты ещё сдвигаются другим шумом: f(p + w(p)). Так берега не выглядят прямыми, как по линейке.</p>`],
        ['Материки', `
          <p>Число материков выбирается между «от» и «до». Каждый материк — цепочка из 3–6 вытянутых эллипсов вдоль изогнутого «хребта»: толще в середине, тоньше к концам (там получаются полуострова). Иногда добавляется боковая ветка — большой полуостров, иногда «отрицательный» эллипс, который выгрызает залив или внутреннее море. Вклад одного эллипса:</p>
          ${F('c = Σ w · e<sup>−q</sup>, &nbsp; q = (вдоль / r<sub>1</sub>)² + (поперёк / r<sub>2</sub>)²')}
          <p>Центры материков раскидываются так, чтобы не слипаться. Поверх добавляется шум берегов в трёх масштабах, а высота = 0,82 · материк + 0,18 · мелкий рельеф. Уровень моря — просто порог: всё, что ниже него, вода.</p>`],
        ['Плиты и горы', `
          <p>Поверхность делится примерно на 18 плит — области вокруг случайных точек (диаграмма Вороного), их границы тоже искривлены шумом. Каждая плита движется в своём направлении и бывает континентальной (если на ней много суши) или океанической. На границе считается, сходятся плиты или расходятся:</p>
          ${F('сближение = −(v<sub>A</sub> − v<sub>B</sub>) · n')}
          <p>где n — направление поперёк границы. Если плиты сталкиваются, вдоль границы встаёт хребет; когда океан подныривает под материк, хребет уходит вглубь суши, а в море остаётся желоб; столкновение двух материков даёт самые высокие горы. Если плиты расходятся — рифтовая долина с плечами, иногда озеро в ней. Если скользят вдоль — невысокие холмы. Гребни рисуются «гребенчатым» шумом 1 − |2·шум − 1|: он даёт острые линии вместо круглых шапок. Ползунок «Горы» меняет высоту всех поднятий.</p>`],
        ['Рельеф и эрозия', `
          <p>Внутри материков вместо одного купола делаются низменности, плато и холмы, а в открытом океане — цепочки вулканических островов над «горячими точками». Затем работает эрозия:</p>
          <ul>
            <li><b>Водная:</b> вода стекает вниз и режет русло тем глубже, чем больше её собралось и чем круче склон: Δh ∝ k · √A · S. Так горы расчленяются долинами.</li>
            <li><b>Осыпание:</b> если склон круче предельного угла, материал сползает вниз, пока склон не станет пологим.</li>
            <li><b>Берега:</b> полоса у моря сглаживается, в холодных широтах прорезаются фьорды, вдоль берега появляются песчаные косы.</li>
          </ul>
          <p>Впадины внутри материков ниже уровня моря не становятся морем: в расчётах климата они считаются сушей чуть выше моря, но их настоящая глубина запоминается. Будет ли в них озеро, решает водный баланс (шаг 9).</p>`],
        ['Температура', `
          <p>Температура хранится как число от 0 до 1. На Земле она почти прямо падает от экватора к полюсу:</p>
          ${F('T = 1 − широта − 0,65 · высота + шум')}
          <p>где широта 0 на экваторе и 1 на полюсе. Примерно: 0 ≈ −35 °C, 0,34 ≈ 0 °C, 0,56 ≈ +18 °C, 1 ≈ +27 °C. Широта перед этим искривляется шумом — так получаются языки тепла и холода, и зоны не лежат ровными полосами. Над морем температура мягче: 0,92 · T + 0,08.</p>
          <p>Для других планет (раздел «Планетная система») считается, сколько света в среднем за год получает каждая широта при данном наклоне оси, и земная кривая пересчитывается под это; часть разницы с Землёй выравнивают ветра и течения.</p>`],
        ['Ветер', `
          {{wind}}
          <p>В каждом полушарии три «ячейки» воздуха. У экватора тёплый воздух поднимается, на 30° опускается — это ячейка Хэдли; дальше ячейка Феррела (30–60°) и полярная (60–90°). У поверхности получаются пассаты (дуют с востока к экватору), западные ветра в умеренных широтах и полярные восточные. Сила ветра в поясе:</p>
          ${F('u = −cos(π · φ′)')}
          <p>где φ′ — широта, растянутая так, что границы ячеек на 30° и 60° попадают в штиль. В штилевых поясах воздух опускается и высыхает — отсюда пустыни на 20–30°. Чтобы ветер не был идеально прямым, к нему добавляется плавное «вихревое» поле из шума (до 35% силы): оно изгибает потоки, но не создаёт замкнутых вихрей. Медленно вращающаяся планета получает одну ячейку на полушарие, быстрая — пять.</p>`],
        ['Течения в океане', `
          {{gyre}}
          <p>Ветер тянет воду за собой (напряжение ветра τ ∝ |w|·w). Разница ветров между широтами закручивает воду в каждом океане, а вращение планеты делает этот круговорот несимметричным: в середине океана вода медленно дрейфует, а обратно возвращается узкой быстрой струёй вдоль западного края океана — так устроены Гольфстрим и Куросио. Это модель Стоммела:</p>
          ${F('ε · ∇²ψ + β · ∂ψ/∂x = rot τ')}
          <p>ψ — «функция тока»: вода течёт вдоль линий ψ = const, скорость u = −∂ψ/∂y, v = ∂ψ/∂x. β — то, как сила Кориолиса растёт к полюсам. Вдали от западного берега остаётся баланс Свердрупа β·v = rot τ (медленный дрейф), у берега трение ε замыкает круг. Уравнение решается на грубой сетке проходами с востока на запад, на берегах ψ = 0; острова меньше ~14 клеток течение не останавливают.</p>
          <p>Добавляются дрейф поверхности (на 30° вправо от ветра в северном полушарии, влево — в южном) и экмановский перенос M = τ × k / f. Там, где он уносит воду от берега или раздвигает её вдоль экватора, снизу поднимается холодная вода.</p>
          <p>Вода переносит тепло. Температура моря двигается вместе с течением и понемногу возвращается к широтной:</p>
          ${F('θ ← θ(x − u·Δt) + λ · (T<sub>широты</sub> − θ)')}
          <p>Из отклонения вычитается среднее по широте (средний перенос тепла уже есть в земной кривой), потом ветер заносит его на сушу, ослабевая с расстоянием. Оно прибавляется к температуре, а у холодных берегов дождей меньше: дождь × e<sup>8·ΔT</sup>.</p>`],
        ['Дожди', `
          {{shadow}}
          <p>Влага считается на грубой сетке. Воздух несёт количество пара q и на каждом шаге приходит туда, куда его несёт ветер (берётся значение из точки, где воздух был шагом раньше). Над морем q подтягивается к испарению 0,35 + 0,65·T: тёплое море даёт больше пара. Над сушей выпадает доля пара:</p>
          ${F('p = q · (r<sub>0</sub> + k · подъём), &nbsp; подъём = w · ∇H')}
          <p>Когда ветер гонит воздух вверх по склону, он остывает и проливается — на наветренной стороне гор мокро. За хребтом воздух опускается, и дождь гасится множителем e<sup>45·подъём</sup> (подъём там отрицательный) — это дождевая тень. Всё, что выше ёмкости воздуха 0,2 + 0,8·T, выпадает сразу. Часть дождя возвращается в воздух (леса испаряют), поэтому влага доходит вглубь материков. У экватора добавляется собственный дождь поднимающегося воздуха, а в 10–40° — муссон: летом суша тянет влажный морской воздух к себе. Ползунок «Пустыни» усиливает выпадение, и воздух высыхает раньше, не долетая вглубь. Итог: индекс дождя 1 − e<sup>−P/P₀</sup>.</p>`],
        ['Реки и озёра', `
          {{d8}}
          <p>Сначала все замкнутые впадины заливаются до края (алгоритм «заливка с приоритетом»), чтобы вода из любой точки могла дойти до моря. Потом для каждой клетки выбирается, куда течёт вода: к самому низкому из восьми соседей, с небольшим «блужданием», чтобы реки изгибались. Затем клетки обходятся от высоких к низким, и вода накапливается:</p>
          ${F('A(клетка) = сток + Σ A(выше по течению) · сохранность')}
          <p>Сток есть только там, где дождей больше, чем в пустыне; в сухих землях река теряет около 1% воды на каждый пиксель пути — большая река может пересечь пустыню, но родиться в ней не может. Река рисуется там, где A больше порога (ползунок «Реки»), короткие системы у берега выбрасываются. Ломаная линия сглаживается, а на равнинах получает меандры.</p>
          <p>Озёра считаются по <b>водному балансу</b>. Для каждой замкнутой котловины известен приток Q — вода, которую приносят реки и дожди на её склонах. Озеро поднимается от самого глубокого места, и с каждой залитой клеткой растут потери: испарение с воды минус дождь на неё, тем больше, чем теплее:</p>
          ${F('Σ<sub>клетки озера</sub> (E − P) = Q, &nbsp; E = k · (T − 0,2)')}
          <p>Уровень останавливается там, где потери сравнялись с притоком. Если вода дошла до края раньше, озеро пресное и переливается: дальше течёт река с остатком воды. Если нет — солёное озеро без стока (как Мёртвое море или Каспий), а там, где стояла бы вода при втрое большем притоке, остаётся солончак. Если воды совсем мало, котловина остаётся сухой (как Долина Смерти); сводка по точке покажет, насколько она ниже уровня моря. Озёра выше по течению забирают свою долю воды, поэтому расчёт повторяется три раза, этого хватает, чтобы всё устоялось.</p>`],
        ['Природные зоны', `
          {{zones}}
          <p>Каждая точка суши получает зону по двум числам: температуре T и влажности m = дождь + бонус гор (склон, поднятый над окрестностями, влажнее равнины вокруг). Таблица выше показывает границы при «Пустынях» 35%; ползунок сдвигает границы пустынь и степей вправо. Высоко в горах зоны идут поясами: луга, потом скалы, потом снег. Вдоль больших медленных рек появляются поймы и болота.</p>
          <p>Осадки для выбора зоны берутся из точки, сдвинутой шумом на несколько клеток: иначе границы шли бы прямыми линиями вдоль поясов ветров. Потом между пустынями и лесами вставляются переходные полосы (степи, саванны) разной ширины, а каждая точка принимает зону, которой больше всего среди её девяти соседей, — так исчезают одиночные пиксели. В обычном режиме похожие зоны объединяются в группы одного цвета, «Больше зон» показывает все.</p>`],
        ['Времена года и лёд', `
          <p>Для любого дня года считается, сколько света получает каждая широта: склонение звезды δ = ε · sin λ, где ε — наклон оси, λ — положение планеты на орбите. Отклонение от среднего за год даёт температуру конкретного момента; море следует за сезонами в четыре раза слабее, потому что запасает тепло. Где T < 0,11, лежит снег, где море холоднее 0,16 — лёд, а у кромки рассыпаются льдины по шуму. Ползунок времени года в «Планетной системе» перерисовывает только этот слой, без новой карты.</p>`],
        ['Сводка по точке', `
          <p>Сводка считается в момент клика из готовых данных карты. Индекс температуры переводится в °C по кусочной шкале. Месяцы: среднее за год + сезонное отклонение этой широты, умноженное на «континентальность» (у моря меньше, вглубь материка больше); на высоте ещё −6,5 °C на каждый километр. Годовые осадки раскладываются по месяцам по типу местности (экватор, муссон, средиземноморье, континент…). По этим 24 числам определяется климат по Кёппену. Оценка «для жизни» складывается из воды рядом, мягкости климата, плодородия, ровности места и вычитает холод, жару, болезни, мерзлоту и крутые склоны.</p>`],
        ['Как рисуется карта', `
          <p>Цвет каждой точки — цвет её зоны, чуть темнее с высотой. Поверх — отмывка рельефа: свет падает с северо-запада, и яркость склона = n · L, где n — нормаль поверхности из уклона высот, L — направление на свет. Море окрашено по глубине полосами, мелководье светлее только у берегов. Береговая линия обводится тёмным, реки тем шире, чем больше в них воды (∝ √A).</p>`],
        ['Приближение: подробный вид', `
          <p>Карта — это сетка, и при простом увеличении её клетки становятся квадратами. Поэтому при приближении (больше ~1,5 точки экрана на клетку) мир рисуется заново, мельче, и детали <b>придумываются</b>, а не хранятся. Всё считается от координат точки в мире и зерна, поэтому одно и то же место всегда выглядит одинаково, а общая картина не меняется.</p>
          <ul>
            <li><b>Высоты:</b> между клетками высота проводится гладкой кривой (бикубическая интерполяция), сверху ложатся более мелкие слои шума. Их сила зависит от крутизны склона: на равнине рельеф спокойный, в горах резкий, причём там шум «гребенчатый», он даёт острые гребни и ущелья:
              ${F('h = h<sub>карты</sub> + d · A, &nbsp; A = 4 · (0,55 · уклон + 0,0006)')}</li>
            <li><b>Реки:</b> реки карты рисуются чёткими линиями и прорезают вдоль себя долину глубиной 0,9·A. Чем ближе, тем больше видно мелких ручьёв: это тот же сток воды (шаг 9), только с порогом в 3–25 раз ниже. Их пути сглаживаются, чтобы не шли углами по сетке.</li>
            <li><b>Вода:</b> берег проходит там, где подробная высота опускается ниже моря, поэтому появляются бухточки, мысы и островки. Видны и озёра, слишком маленькие для карты. На ровной влажной земле появляются озёра в несколько километров, и в холоде их гораздо больше: так выглядят старые ледниковые равнины, как в Финляндии или Канаде.</li>
            <li><b>Мелкие формы:</b> совсем близко склоны изрезаны сухими оврагами: это тот же сток ещё выше, до мест, где начинаются ручьи. В песчаных морях жарких пустынь встают дюны (пологие с наветренной стороны, крутые с подветренной), на болотах и мокром плоском дне долин видны кочки и бочажки. На низких тёплых берегах лежат песчаные пляжи, на крутых выходит голая скала, а в холодных горах по долинам сползают языки ледников.</li>
            <li><b>Зоны:</b> граница между зонами выбирается по доле каждой зоны среди четырёх ближайших клеток плюс шум, поэтому края рваные, без ступенек. Горные пояса (скалы, луга, снег) считаются заново по подробной высоте: вершины белеют, долины зеленеют.</li>
          </ul>
          <p>Рисуется квадратами по 256 точек на постоянной сетке, отдельной для каждого уровня приближения (2, 4, 8 и 16 точек на клетку). Сначала то, что видно, потом полоса вокруг окна. Считают их несколько фоновых потоков браузера, чтобы страница не замирала. Готовые квадраты запоминаются, поэтому уже показанное место появляется сразу. Шкала в углу считает длину вдоль меридиана для мира размером с Землю (40 000 км по экватору).</p>`],
      ],
    },

    en: {
      L: {
        wind: 'Wind belts', polar: 'polar', ferrel: 'Ferrel', hadley: 'Hadley', calm: 'calm, dry',
        shadow: 'Rain shadow', sea: 'sea', wet: 'rain', dry: 'dry',
        gyre: 'An ocean gyre', westerlies: 'westerlies', trades: 'trade winds', wbc: 'fast, warm', drift: 'slow drift', cold: 'cold',
        d8: 'Water flow', smooth: 'steps → a smooth river',
        zones: 'Zone table', moist: 'moisture →', temp: 'warmth →',
      },
      intro: 'How the generator builds a world, from random numbers to natural zones. Everything is computed in the browser in a few seconds; there are no ready-made maps. The same seed always gives the same world, because every random choice comes from a number generator started with that seed.',
      order: 'Order of the steps: heights → plates and mountains → erosion → temperature → wind → currents → rain → rivers and lakes → natural zones → drawing → the detailed view when zoomed in.',
      s: [
        ['Noise: what the shapes are made of', `
          <p>Almost everything on the map starts with <b>noise</b>: random numbers sit at the nodes of a grid and values flow smoothly between them. One layer of noise is even hills of one size. Add several layers, each half the size and half the strength of the one before, and you get continents, bays and pebbles at once (fractal noise, fBm):</p>
          ${F('f(p) = Σ<sub>k</sub> g<sup>k</sup> · noise(2<sup>k</sup>·p), &nbsp; g ≈ 0.5')}
          <p>The noise grid repeats across the width of the map, so the east edge matches the west edge: the world closes into a ring, like a real planet. Before a value is read, the coordinates are shifted by another noise: f(p + w(p)). That keeps coasts from looking ruler-straight.</p>`],
        ['Continents', `
          <p>The number of continents is picked between "from" and "to". Each continent is a chain of 3–6 stretched ellipses along a bending "spine": thick in the middle, thin at the ends (peninsulas). Sometimes a side branch is added (a large peninsula), sometimes a "negative" ellipse that bites out a bay or an inland sea. One ellipse adds:</p>
          ${F('c = Σ w · e<sup>−q</sup>, &nbsp; q = (along / r<sub>1</sub>)² + (across / r<sub>2</sub>)²')}
          <p>The centres are spread so continents do not stick together. Coast noise at three scales goes on top, and height = 0.82 · continent + 0.18 · fine relief. Sea level is simply a threshold: everything below it is water.</p>`],
        ['Plates and mountains', `
          <p>The surface is split into about 18 plates — regions around random points (a Voronoi diagram) with borders bent by noise. Each plate moves its own way and is continental (if much of it is land) or oceanic. At a border the generator checks whether the plates meet or part:</p>
          ${F('closing = −(v<sub>A</sub> − v<sub>B</sub>) · n')}
          <p>where n points across the border. Colliding plates raise a range along it; where ocean dives under a continent, the range moves inland and a trench stays in the sea; two continents colliding make the highest mountains. Parting plates make a rift valley with shoulders, sometimes with a lake. Plates sliding past each other make low hills. Crests use "ridged" noise 1 − |2·noise − 1|, which gives sharp lines instead of round caps. The Mountains slider scales every uplift.</p>`],
        ['Relief and erosion', `
          <p>Inside continents, lowlands, plateaus and hills replace a single dome, and chains of volcanic islands rise over hotspots in the open ocean. Then erosion works:</p>
          <ul>
            <li><b>Water:</b> it runs downhill and cuts deeper the more of it has gathered and the steeper the slope: Δh ∝ k · √A · S. Mountains get valleys.</li>
            <li><b>Slides:</b> a slope steeper than the limit angle sheds material downhill until it is gentle.</li>
            <li><b>Coasts:</b> a band by the sea is smoothed, fjords are cut in cold latitudes, sand bars run along the shore.</li>
          </ul>
          <p>Basins inside continents below sea level do not become sea: the climate sums treat them as land just above the sea, but their real depth is kept. Whether they hold a lake is decided by the water balance (step 9).</p>`],
        ['Temperature', `
          <p>Temperature is kept as a number from 0 to 1. On Earth it falls almost linearly from the equator to the pole:</p>
          ${F('T = 1 − latitude − 0.65 · height + noise')}
          <p>with latitude 0 at the equator and 1 at the pole. Roughly: 0 ≈ −35 °C, 0.34 ≈ 0 °C, 0.56 ≈ +18 °C, 1 ≈ +27 °C. Latitude is bent by noise first, which makes tongues of warmth and cold so zones are not straight bands. Over the sea temperature is milder: 0.92 · T + 0.08.</p>
          <p>For other planets ("Planetary system") the generator works out how much light each latitude gets over a year at the given axial tilt and rescales Earth's curve; winds and currents even out part of the difference from Earth.</p>`],
        ['Wind', `
          {{wind}}
          <p>Each hemisphere has three "cells" of air. At the equator warm air rises and at 30° it sinks — the Hadley cell; then the Ferrel cell (30–60°) and the polar cell (60–90°). At the surface this gives the trade winds (from the east towards the equator), westerlies in the middle latitudes and polar easterlies. Belt wind strength:</p>
          ${F('u = −cos(π · φ′)')}
          <p>where φ′ is latitude stretched so the cell borders at 30° and 60° fall in calms. In the calm belts air sinks and dries — hence deserts at 20–30°. So that the wind is not perfectly straight, a smooth swirling field made from noise is added (up to 35% of the strength): it bends the flow but makes no closed eddies. A slowly turning planet has one cell per hemisphere, a fast one five.</p>`],
        ['Ocean currents', `
          {{gyre}}
          <p>Wind drags the water along (wind stress τ ∝ |w|·w). The change of wind between latitudes spins the water of each ocean, and the planet's rotation makes the gyre lopsided: in the middle of the ocean the water drifts slowly, and it comes back in a narrow fast current along the western edge of the ocean — the Gulf Stream and the Kuroshio work this way. This is Stommel's model:</p>
          ${F('ε · ∇²ψ + β · ∂ψ/∂x = curl τ')}
          <p>ψ is the stream function: water flows along lines ψ = const, speed u = −∂ψ/∂y, v = ∂ψ/∂x. β is how the Coriolis force grows towards the poles. Far from the western shore Sverdrup's balance β·v = curl τ remains (slow drift); near it friction ε closes the loop. The equation is solved on a coarse grid in sweeps from east to west, with ψ = 0 on the shores; islands smaller than ~14 cells do not stop a current.</p>
          <p>Added on top: the surface drift (30° to the right of the wind in the north, to the left in the south) and the Ekman transport M = τ × k / f. Where it carries water away from a coast or apart along the equator, cold water rises from below.</p>
          <p>Water carries heat. Sea temperature moves with the current and slowly returns to that of its latitude:</p>
          ${F('θ ← θ(x − u·Δt) + λ · (T<sub>latitude</sub> − θ)')}
          <p>The mean of each latitude is taken out of the anomaly (the mean heat transport is already in Earth's curve), then the wind carries it inland, fading with distance. It is added to the temperature, and cold coasts get less rain: rain × e<sup>8·ΔT</sup>.</p>`],
        ['Rain', `
          {{shadow}}
          <p>Moisture is computed on a coarse grid. Air carries an amount of vapour q and each step moves where the wind takes it (the value is taken from where the air was a step before). Over the sea q is pulled towards evaporation 0.35 + 0.65·T: a warm sea gives more vapour. Over land a share of the vapour falls:</p>
          ${F('p = q · (r<sub>0</sub> + k · lift), &nbsp; lift = w · ∇H')}
          <p>When wind pushes air up a slope, it cools and rains — the windward side of mountains is wet. Behind the range the air sinks and rain is damped by e<sup>45·lift</sup> (lift is negative there) — the rain shadow. Anything above the air's capacity 0.2 + 0.8·T falls at once. Part of the rain goes back to the air (forests evaporate), so moisture reaches deep inland. Near the equator rising air adds rain of its own, and at 10–40° there is the monsoon: in summer land draws moist sea air towards itself. The Deserts slider makes rain fall sooner, so air dries before it gets far inland. The result is a rain index 1 − e<sup>−P/P₀</sup>.</p>`],
        ['Rivers and lakes', `
          {{d8}}
          <p>First every closed hollow is filled to its rim ("priority flood"), so water from any point can reach the sea. Then each cell chooses where its water goes: to the lowest of its eight neighbours, with a little "wandering" so rivers bend. Cells are then visited from high to low and water adds up:</p>
          ${F('A(cell) = runoff + Σ A(upstream) · kept')}
          <p>There is runoff only where it rains more than in a desert; in dry land a river loses about 1% of its water per pixel — a big river can cross a desert but cannot be born in one. A river is drawn where A is above the threshold (the Rivers slider); short coastal systems are dropped. The jagged line is smoothed and gets meanders on flat ground.</p>
          <p>Lakes come from the <b>water balance</b>. Each closed basin has an inflow Q: the water its rivers and the rain on its slopes bring. The lake rises from the deepest point, and every flooded cell adds a loss: evaporation from the water minus the rain on it, larger where it is warmer:</p>
          ${F('Σ<sub>lake cells</sub> (E − P) = Q, &nbsp; E = k · (T − 0.2)')}
          <p>The level stops where the loss equals the inflow. If the water reaches the rim first, the lake is fresh and spills: a river carries the rest on. If not, it is a salt lake with no outlet (like the Dead Sea or the Caspian), and where the water would stand with three times the inflow a salt flat is left. With very little water the basin stays dry (like Death Valley); the point summary shows how far below sea level it lies. Lakes upstream take their share of the water, so the sums are repeated three times, which is enough for everything to settle.</p>`],
        ['Natural zones', `
          {{zones}}
          <p>Every point of land gets a zone from two numbers: temperature T and moisture m = rain + a mountain bonus (a slope raised above its surroundings is wetter than the plain around it). The table above shows the borders with Deserts at 35%; the slider moves the desert and steppe borders to the right. High in the mountains zones form belts: meadows, then rock, then snow. Floodplains and wetlands appear along big slow rivers.</p>
          <p>The rain used to choose the zone is read at a point shifted a few cells by noise: otherwise the borders would run as straight lines along the wind belts. Then transition belts (steppes, savannas) of varying width are put between deserts and forests, and every point takes the zone most common among its nine neighbours, so lone pixels disappear. Normally similar zones are joined in groups of one colour; "More zones" shows them all.</p>`],
        ['Seasons and ice', `
          <p>For any day of the year the generator works out how much light each latitude gets: the star's declination δ = ε · sin λ, where ε is the axial tilt and λ the planet's place on its orbit. The difference from the yearly mean gives the temperature of that moment; the sea follows the seasons four times more weakly because it stores heat. Where T < 0.11 there is snow, where the sea is colder than 0.16 there is ice, and floes scatter along the edge by noise. The season slider in "Planetary system" redraws only this layer, no new map.</p>`],
        ['The point summary', `
          <p>The summary is computed when you click, from the data of the map. The temperature index is turned into °C on a piecewise scale. Months: the yearly mean + the seasonal swing of that latitude times "continentality" (smaller by the sea, larger inland); high up another −6.5 °C per kilometre. Yearly rain is spread over the months by the kind of place (equator, monsoon, Mediterranean, continent…). These 24 numbers give the Köppen climate. The living score adds water nearby, a mild climate, fertile soil and level ground, and takes off cold, heat, disease, permafrost and steep slopes.</p>`],
        ['How the map is drawn', `
          <p>Each point gets the colour of its zone, a little darker with height. On top goes hillshading: light comes from the north-west, and the brightness of a slope = n · L, where n is the surface normal from the height gradient and L the direction to the light. The sea is coloured by depth in bands, shallows are lighter only near coasts. The coastline is outlined in dark, and rivers are wider the more water they carry (∝ √A).</p>`],
        ['Zooming in: the detailed view', `
          <p>The map is a grid, and simply enlarging it turns its cells into squares. So when you zoom in (more than ~1.5 screen pixels per cell), the world is drawn again, finer, and the details are <b>invented</b>, not stored. Everything is computed from the point's world coordinates and the seed, so a place always looks the same, and the big picture never changes.</p>
          <ul>
            <li><b>Heights:</b> between cells the height follows a smooth curve (bicubic interpolation), with finer layers of noise on top. Their strength depends on the steepness: plains stay calm, mountains get rough, and there the noise is "ridged", giving sharp crests and gorges:
              ${F('h = h<sub>map</sub> + d · A, &nbsp; A = 4 · (0.55 · slope + 0.0006)')}</li>
            <li><b>Rivers:</b> the map's rivers are drawn as sharp lines and cut a valley 0.9·A deep along their course. The closer you get, the more small streams appear: the same drainage (step 9) with a threshold 3–25 times lower. Their courses are smoothed so they do not follow the grid at right angles.</li>
            <li><b>Water:</b> the coast runs where the fine height drops below the sea, so coves, capes and islets appear. Lakes too small for the map show up. Wet flat land gets lakes a few km across, many more in the cold: this is what old glacier beds look like, as in Finland or Canada.</li>
            <li><b>Small forms:</b> closest in, slopes are cut by dry gullies: the same drainage further up still, ending where the streams begin. Sand seas in hot deserts get dunes (gentle on the windward side, steep on the lee side); wetlands and wet flat valley floors get marshes with tussocks and pools. Low warm coasts get sandy beaches, steep coasts bare rock, and in cold mountains glacier tongues flow down the valleys.</li>
            <li><b>Zones:</b> the border between zones is chosen by the share of each zone among the four nearest cells plus noise, so edges are ragged, not stepped. Mountain belts (rock, meadows, snow) are worked out again from the fine heights: peaks turn white, valleys green.</li>
          </ul>
          <p>It is drawn in squares of 256 pixels on a fixed grid, one per zoom level (2, 4, 8 and 16 pixels per cell). The visible ones come first, then a ring around the window. Several background threads of the browser compute them, so the page does not freeze. Finished squares are kept, so a place you have already seen comes back at once. The scale bar in the corner measures along a meridian for an Earth-sized world (40,000 km round the equator).</p>`],
      ],
    },

    de: {
      L: {
        wind: 'Windgürtel', polar: 'polar', ferrel: 'Ferrel', hadley: 'Hadley', calm: 'Flaute, trocken',
        shadow: 'Regenschatten', sea: 'Meer', wet: 'Regen', dry: 'trocken',
        gyre: 'Ein Meereswirbel', westerlies: 'Westwinde', trades: 'Passate', wbc: 'schnell, warm', drift: 'langsame Drift', cold: 'kalt',
        d8: 'Wasserabfluss', smooth: 'Stufen → ein glatter Fluss',
        zones: 'Zonentabelle', moist: 'Feuchte →', temp: 'Wärme →',
      },
      intro: 'Wie der Generator eine Welt baut, von Zufallszahlen bis zu den Naturzonen. Alles wird in wenigen Sekunden im Browser berechnet, fertige Karten gibt es nicht. Derselbe Startwert ergibt immer dieselbe Welt, weil jeder Zufall aus einem Zahlengenerator kommt, der mit diesem Startwert gestartet wird.',
      order: 'Reihenfolge: Höhen → Platten und Gebirge → Erosion → Temperatur → Wind → Strömungen → Regen → Flüsse und Seen → Naturzonen → Zeichnung → Detailansicht beim Hineinzoomen.',
      s: [
        ['Rauschen: woraus die Formen bestehen', `
          <p>Fast alles auf der Karte beginnt mit <b>Rauschen</b>: In den Knoten eines Gitters liegen Zufallszahlen, dazwischen gehen die Werte weich ineinander über. Eine Schicht Rauschen sind gleich große Hügel. Legt man mehrere Schichten übereinander, jede halb so groß und halb so stark wie die vorige, entstehen Kontinente, Buchten und Kiesel zugleich (fraktales Rauschen, fBm):</p>
          ${F('f(p) = Σ<sub>k</sub> g<sup>k</sup> · Rauschen(2<sup>k</sup>·p), &nbsp; g ≈ 0,5')}
          <p>Das Gitter wiederholt sich über die Breite der Karte, deshalb passt der Ostrand zum Westrand: Die Welt schließt sich zum Ring wie ein echter Planet. Bevor ein Wert gelesen wird, verschiebt ein weiteres Rauschen die Koordinaten: f(p + w(p)). So wirken Küsten nicht wie mit dem Lineal gezogen.</p>`],
        ['Kontinente', `
          <p>Die Zahl der Kontinente liegt zwischen „von“ und „bis“. Jeder Kontinent ist eine Kette aus 3–6 gestreckten Ellipsen entlang eines gebogenen „Rückgrats“: dick in der Mitte, dünn an den Enden (Halbinseln). Manchmal kommt ein Seitenast dazu (eine große Halbinsel), manchmal eine „negative“ Ellipse, die eine Bucht oder ein Binnenmeer ausbeißt. Eine Ellipse trägt bei:</p>
          ${F('c = Σ w · e<sup>−q</sup>, &nbsp; q = (längs / r<sub>1</sub>)² + (quer / r<sub>2</sub>)²')}
          <p>Die Mittelpunkte werden so verteilt, dass die Kontinente nicht zusammenkleben. Darüber kommt Küstenrauschen in drei Maßstäben, und Höhe = 0,82 · Kontinent + 0,18 · feines Relief. Der Meeresspiegel ist einfach eine Schwelle: Alles darunter ist Wasser.</p>`],
        ['Platten und Gebirge', `
          <p>Die Oberfläche wird in etwa 18 Platten geteilt — Gebiete um Zufallspunkte (ein Voronoi-Diagramm), deren Grenzen ebenfalls durch Rauschen gebogen sind. Jede Platte bewegt sich in ihre Richtung und ist kontinental (wenn viel Land auf ihr liegt) oder ozeanisch. An einer Grenze wird geprüft, ob die Platten aufeinander zu- oder auseinanderdriften:</p>
          ${F('Annäherung = −(v<sub>A</sub> − v<sub>B</sub>) · n')}
          <p>wobei n quer zur Grenze zeigt. Stoßen Platten zusammen, erhebt sich dort ein Gebirge; taucht Ozean unter einen Kontinent, rückt das Gebirge ins Land und im Meer bleibt ein Graben; zwei kollidierende Kontinente ergeben die höchsten Berge. Driften Platten auseinander, entsteht ein Grabenbruch mit Schultern, manchmal mit einem See. Gleiten sie aneinander vorbei, entstehen niedrige Hügel. Grate entstehen aus „gratigem“ Rauschen 1 − |2·Rauschen − 1|: scharfe Linien statt runder Kuppen. Der Regler „Gebirge“ skaliert alle Hebungen.</p>`],
        ['Relief und Erosion', `
          <p>Im Inneren der Kontinente ersetzen Tiefländer, Hochebenen und Hügel eine einzige Kuppel, und über Hotspots im offenen Ozean steigen Ketten von Vulkaninseln auf. Dann arbeitet die Erosion:</p>
          <ul>
            <li><b>Wasser:</b> Es fließt bergab und schneidet umso tiefer, je mehr sich gesammelt hat und je steiler der Hang ist: Δh ∝ k · √A · S. Gebirge bekommen Täler.</li>
            <li><b>Rutschungen:</b> Ein Hang, steiler als der Grenzwinkel, gibt Material nach unten ab, bis er flach genug ist.</li>
            <li><b>Küsten:</b> Ein Streifen am Meer wird geglättet, in kalten Breiten werden Fjorde eingeschnitten, entlang der Küste laufen Sandbänke.</li>
          </ul>
          <p>Senken im Inneren der Kontinente unter dem Meeresspiegel werden nicht zum Meer: Für die Klimarechnung gelten sie als Land knapp über dem Meer, ihre echte Tiefe wird aber gemerkt. Ob sie einen See tragen, entscheidet die Wasserbilanz (Schritt 9).</p>`],
        ['Temperatur', `
          <p>Die Temperatur wird als Zahl von 0 bis 1 gespeichert. Auf der Erde fällt sie fast linear vom Äquator zum Pol:</p>
          ${F('T = 1 − Breite − 0,65 · Höhe + Rauschen')}
          <p>mit Breite 0 am Äquator und 1 am Pol. Etwa: 0 ≈ −35 °C, 0,34 ≈ 0 °C, 0,56 ≈ +18 °C, 1 ≈ +27 °C. Vorher wird die Breite durch Rauschen gebogen, so entstehen Zungen von Wärme und Kälte, und die Zonen liegen nicht als gerade Streifen. Über dem Meer ist die Temperatur milder: 0,92 · T + 0,08.</p>
          <p>Für andere Planeten („Planetensystem“) wird berechnet, wie viel Licht jede Breite im Jahresmittel bei der gegebenen Achsneigung bekommt, und die Erdkurve wird darauf umgerechnet; Winde und Strömungen gleichen einen Teil des Unterschieds zur Erde aus.</p>`],
        ['Wind', `
          {{wind}}
          <p>Jede Halbkugel hat drei Luft-„Zellen“. Am Äquator steigt warme Luft auf und sinkt bei 30° ab — die Hadley-Zelle; dann folgen die Ferrel-Zelle (30–60°) und die Polarzelle (60–90°). Am Boden ergibt das die Passate (von Osten zum Äquator), Westwinde in mittleren Breiten und polare Ostwinde. Windstärke im Gürtel:</p>
          ${F('u = −cos(π · φ′)')}
          <p>wobei φ′ die so gestreckte Breite ist, dass die Zellgrenzen bei 30° und 60° in Flauten fallen. In den Flautengürteln sinkt die Luft ab und trocknet — daher Wüsten bei 20–30°. Damit der Wind nicht völlig gerade weht, kommt ein weiches Wirbelfeld aus Rauschen dazu (bis 35 % der Stärke): Es biegt die Strömung, bildet aber keine geschlossenen Wirbel. Ein langsam drehender Planet hat eine Zelle pro Halbkugel, ein schneller fünf.</p>`],
        ['Meeresströmungen', `
          {{gyre}}
          <p>Der Wind zieht das Wasser mit (Windschub τ ∝ |w|·w). Der Unterschied der Winde zwischen den Breiten setzt das Wasser jedes Ozeans in Drehung, und die Drehung des Planeten macht den Wirbel schief: In der Mitte des Ozeans driftet das Wasser langsam, zurück kommt es in einer schmalen schnellen Strömung am Westrand des Ozeans — so funktionieren Golfstrom und Kuroshio. Das ist Stommels Modell:</p>
          ${F('ε · ∇²ψ + β · ∂ψ/∂x = rot τ')}
          <p>ψ ist die Stromfunktion: Wasser fließt entlang der Linien ψ = const, Geschwindigkeit u = −∂ψ/∂y, v = ∂ψ/∂x. β beschreibt, wie die Corioliskraft zu den Polen wächst. Fern vom Westufer bleibt das Sverdrup-Gleichgewicht β·v = rot τ (langsame Drift), am Ufer schließt die Reibung ε den Kreis. Die Gleichung wird auf einem groben Gitter in Durchgängen von Ost nach West gelöst, mit ψ = 0 an den Ufern; Inseln unter ~14 Zellen halten keine Strömung auf.</p>
          <p>Dazu kommen die Oberflächendrift (30° rechts vom Wind im Norden, links im Süden) und der Ekman-Transport M = τ × k / f. Wo er Wasser von einer Küste wegträgt oder am Äquator auseinanderzieht, steigt kaltes Wasser von unten auf.</p>
          <p>Wasser trägt Wärme. Die Meerestemperatur wandert mit der Strömung und kehrt langsam zu der ihrer Breite zurück:</p>
          ${F('θ ← θ(x − u·Δt) + λ · (T<sub>Breite</sub> − θ)')}
          <p>Vom Unterschied wird das Mittel jeder Breite abgezogen (der mittlere Wärmetransport steckt schon in der Erdkurve), dann trägt der Wind ihn ins Land, schwächer mit der Entfernung. Er wird zur Temperatur addiert, und kalte Küsten bekommen weniger Regen: Regen × e<sup>8·ΔT</sup>.</p>`],
        ['Regen', `
          {{shadow}}
          <p>Die Feuchte wird auf einem groben Gitter berechnet. Luft trägt eine Dampfmenge q und zieht in jedem Schritt dorthin, wohin der Wind sie bringt (der Wert kommt von dort, wo die Luft einen Schritt zuvor war). Über dem Meer nähert sich q der Verdunstung 0,35 + 0,65·T: Warmes Meer gibt mehr Dampf. Über Land fällt ein Teil des Dampfes:</p>
          ${F('p = q · (r<sub>0</sub> + k · Hebung), &nbsp; Hebung = w · ∇H')}
          <p>Drückt der Wind Luft einen Hang hinauf, kühlt sie ab und regnet sich aus — die Luvseite der Berge ist nass. Hinter dem Kamm sinkt die Luft, und der Regen wird mit e<sup>45·Hebung</sup> gedämpft (die Hebung ist dort negativ) — der Regenschatten. Alles über dem Fassungsvermögen der Luft 0,2 + 0,8·T fällt sofort. Ein Teil des Regens geht zurück in die Luft (Wälder verdunsten), so gelangt Feuchte tief ins Land. Am Äquator bringt aufsteigende Luft eigenen Regen, und bei 10–40° gibt es den Monsun: Im Sommer zieht das Land feuchte Meeresluft an. Der Regler „Wüsten“ lässt Regen früher fallen, die Luft trocknet aus, bevor sie weit ins Land kommt. Ergebnis: ein Regenindex 1 − e<sup>−P/P₀</sup>.</p>`],
        ['Flüsse und Seen', `
          {{d8}}
          <p>Zuerst wird jede geschlossene Senke bis zum Rand gefüllt („Priority Flood“), damit Wasser von jedem Punkt das Meer erreichen kann. Dann wählt jede Zelle, wohin ihr Wasser fließt: zum tiefsten ihrer acht Nachbarn, mit etwas „Wandern“, damit Flüsse sich biegen. Danach werden die Zellen von hoch nach tief besucht, und das Wasser summiert sich:</p>
          ${F('A(Zelle) = Abfluss + Σ A(flussaufwärts) · erhalten')}
          <p>Abfluss gibt es nur, wo es mehr regnet als in einer Wüste; in trockenem Land verliert ein Fluss etwa 1 % seines Wassers pro Pixel — ein großer Fluss kann eine Wüste durchqueren, aber nicht in ihr entspringen. Ein Fluss wird gezeichnet, wo A über der Schwelle liegt (Regler „Flüsse“); kurze Küstensysteme fallen weg. Die zackige Linie wird geglättet und bekommt im Flachland Mäander.</p>
          <p>Seen entstehen aus der <b>Wasserbilanz</b>. Jedes geschlossene Becken hat einen Zufluss Q: das Wasser, das seine Flüsse und der Regen auf seinen Hängen bringen. Der See steigt vom tiefsten Punkt an, und jede überflutete Zelle bringt einen Verlust: Verdunstung vom Wasser minus Regen darauf, umso größer, je wärmer es ist:</p>
          ${F('Σ<sub>Seezellen</sub> (E − P) = Q, &nbsp; E = k · (T − 0,2)')}
          <p>Der Spiegel bleibt dort stehen, wo der Verlust dem Zufluss gleicht. Erreicht das Wasser vorher den Rand, ist der See süß und läuft über: Ein Fluss trägt den Rest weiter. Wenn nicht, ist es ein Salzsee ohne Abfluss (wie das Tote Meer oder das Kaspische Meer), und wo das Wasser bei dreifachem Zufluss stünde, bleibt eine Salzpfanne. Bei sehr wenig Wasser bleibt das Becken trocken (wie das Death Valley); die Punktübersicht zeigt, wie tief es unter dem Meeresspiegel liegt. Seen weiter oben nehmen ihren Teil des Wassers, deshalb wird dreimal gerechnet, das reicht, damit sich alles einpendelt.</p>`],
        ['Naturzonen', `
          {{zones}}
          <p>Jeder Landpunkt bekommt seine Zone aus zwei Zahlen: Temperatur T und Feuchte m = Regen + Gebirgsbonus (ein Hang, der über seine Umgebung ragt, ist feuchter als die Ebene ringsum). Die Tabelle zeigt die Grenzen bei „Wüsten“ 35 %; der Regler schiebt die Grenzen von Wüste und Steppe nach rechts. Hoch im Gebirge bilden die Zonen Stufen: Matten, dann Fels, dann Schnee. An großen langsamen Flüssen entstehen Auen und Sümpfe.</p>
          <p>Der Niederschlag für die Wahl der Zone wird an einem um einige Zellen per Rauschen verschobenen Punkt gelesen: Sonst verliefen die Grenzen als gerade Linien entlang der Windgürtel. Dann kommen Übergangsstreifen (Steppen, Savannen) wechselnder Breite zwischen Wüsten und Wäldern, und jeder Punkt nimmt die Zone an, die unter seinen neun Nachbarn am häufigsten ist, so verschwinden einzelne Pixel. Normalerweise werden ähnliche Zonen zu Gruppen einer Farbe zusammengefasst; „Mehr Zonen“ zeigt alle.</p>`],
        ['Jahreszeiten und Eis', `
          <p>Für jeden Tag des Jahres wird berechnet, wie viel Licht jede Breite bekommt: die Deklination des Sterns δ = ε · sin λ, wobei ε die Achsneigung und λ der Ort des Planeten auf seiner Bahn ist. Der Unterschied zum Jahresmittel ergibt die Temperatur dieses Moments; das Meer folgt den Jahreszeiten viermal schwächer, weil es Wärme speichert. Wo T < 0,11 ist, liegt Schnee, wo das Meer kälter als 0,16 ist, Eis, und am Rand verstreuen sich Schollen nach Rauschen. Der Jahreszeitenregler im „Planetensystem“ zeichnet nur diese Schicht neu, keine neue Karte.</p>`],
        ['Die Punktübersicht', `
          <p>Die Übersicht wird beim Klick aus den Daten der Karte berechnet. Der Temperaturindex wird über eine stückweise Skala in °C umgerechnet. Monate: Jahresmittel + jahreszeitliche Schwankung dieser Breite mal „Kontinentalität“ (am Meer kleiner, im Inland größer); in der Höhe zusätzlich −6,5 °C pro Kilometer. Der Jahresniederschlag wird nach der Art des Ortes auf die Monate verteilt (Äquator, Monsun, Mittelmeer, Kontinent…). Aus diesen 24 Zahlen folgt das Klima nach Köppen. Die Bewertung zum Leben zählt Wasser in der Nähe, mildes Klima, fruchtbaren Boden und ebenes Gelände und zieht Kälte, Hitze, Krankheiten, Dauerfrost und steile Hänge ab.</p>`],
        ['Wie die Karte gezeichnet wird', `
          <p>Jeder Punkt bekommt die Farbe seiner Zone, mit der Höhe etwas dunkler. Darüber liegt eine Reliefschattierung: Das Licht kommt aus Nordwest, und die Helligkeit eines Hangs = n · L, wobei n die Flächennormale aus dem Höhengefälle und L die Richtung zum Licht ist. Das Meer ist in Stufen nach Tiefe gefärbt, Flachwasser ist nur nahe der Küste heller. Die Küstenlinie ist dunkel umrandet, und Flüsse sind umso breiter, je mehr Wasser sie führen (∝ √A).</p>`],
        ['Hineinzoomen: die Detailansicht', `
          <p>Die Karte ist ein Raster, und beim bloßen Vergrößern werden ihre Zellen zu Quadraten. Darum wird die Welt beim Hineinzoomen (mehr als ~1,5 Bildschirmpunkte pro Zelle) feiner neu gezeichnet, und die Details werden <b>erfunden</b>, nicht gespeichert. Alles wird aus den Weltkoordinaten des Punktes und dem Startwert berechnet, darum sieht ein Ort immer gleich aus, und das Gesamtbild ändert sich nicht.</p>
          <ul>
            <li><b>Höhen:</b> Zwischen den Zellen folgt die Höhe einer glatten Kurve (bikubische Interpolation), darüber liegen feinere Rauschschichten. Ihre Stärke hängt von der Steilheit ab: Ebenen bleiben ruhig, Gebirge werden schroff, und dort ist das Rauschen „gratförmig“ und ergibt scharfe Kämme und Schluchten:
              ${F('h = h<sub>Karte</sub> + d · A, &nbsp; A = 4 · (0,55 · Gefälle + 0,0006)')}</li>
            <li><b>Flüsse:</b> Die Flüsse der Karte werden als scharfe Linien gezeichnet und schneiden entlang ihres Laufs ein Tal von 0,9·A Tiefe. Je näher man kommt, desto mehr kleine Bäche erscheinen: derselbe Abfluss (Schritt 9) mit einer 3- bis 25-mal niedrigeren Schwelle. Ihre Läufe werden geglättet, damit sie nicht rechtwinklig dem Raster folgen.</li>
            <li><b>Wasser:</b> Die Küste verläuft dort, wo die feine Höhe unter das Meer sinkt, so entstehen Buchten, Kaps und Inselchen. Seen, die für die Karte zu klein sind, werden sichtbar. Flaches feuchtes Land bekommt Seen von einigen Kilometern, in der Kälte viel mehr: So sehen alte Gletscherbetten aus, wie in Finnland oder Kanada.</li>
            <li><b>Kleine Formen:</b> Ganz nah werden Hänge von trockenen Rinnen durchzogen: derselbe Abfluss noch weiter oberhalb, bis dort, wo die Bäche beginnen. In Sandmeeren heißer Wüsten erheben sich Dünen (sanft auf der Luvseite, steil auf der Leeseite), in Feuchtgebieten und auf nassen flachen Talböden erscheinen Sümpfe mit Bulten und Tümpeln. Flache warme Küsten bekommen Sandstrände, steile Küsten nackten Fels, und in kalten Gebirgen fließen Gletscherzungen die Täler hinab.</li>
            <li><b>Zonen:</b> Die Grenze zwischen Zonen wird nach dem Anteil jeder Zone unter den vier nächsten Zellen plus Rauschen gewählt, darum sind die Ränder zerrissen, ohne Stufen. Gebirgsgürtel (Fels, Matten, Schnee) werden aus den feinen Höhen neu berechnet: Gipfel werden weiß, Täler grün.</li>
          </ul>
          <p>Gezeichnet wird in Quadraten von 256 Punkten auf einem festen Raster, eines je Zoomstufe (2, 4, 8 und 16 Punkte pro Zelle). Zuerst das Sichtbare, dann ein Ring um das Fenster. Mehrere Hintergrund-Threads des Browsers berechnen sie, damit die Seite nicht stockt. Fertige Quadrate werden behalten, darum erscheint ein schon gesehener Ort sofort. Der Maßstab in der Ecke misst entlang eines Meridians für eine erdgroße Welt (40 000 km am Äquator).</p>`],
      ],
    },
  };

  // pictures need the language labels: put them in when the text is built
  function build() {
    const T = TEXT[lang()] || TEXT.ru;
    const fill = (html) => html
      .replace('{{wind}}', () => svgWind(T.L))
      .replace('{{gyre}}', () => svgGyre(T.L))
      .replace('{{shadow}}', () => svgShadow(T.L))
      .replace('{{d8}}', () => svgD8(T.L))
      .replace('{{zones}}', () => svgZones(T.L));
    body.innerHTML = `
      <p class="algos__intro">${T.intro}</p>
      <p class="algos__order">${T.order}</p>
      ${T.s.map(([h, html], k) => `
        <section class="alg">
          <h3 class="alg__title"><span class="alg__num">${k + 1}</span>${h}</h3>
          ${fill(html)}
        </section>`).join('')}`;
    body.dataset.lang = lang();
  }

  // built on the first opening (and again if the language changed)
  host.addEventListener('toggle', () => {
    if (host.open && body.dataset.lang !== lang()) build();
  });
  host.open = false; // always folded when the page loads

  host.hidden = false; // open to every reader
})();
