/* The worker the design bench talks to.
 *
 * Everything that touches RDKit happens in here -- assembly, scoring,
 * decomposition, drawing -- so a run over a few thousand combinations never
 * freezes the page.  The UI thread holds no molecules at all; it asks for
 * rows and for SVG and renders what comes back.
 *
 * Messages in:  init | decompose | scan | enumerate | draw | nearest | cancel
 * Messages out: ready | progress | result | error
 */
/* global importScripts, initRDKitModule, LASChem, LASDecompose, LASDesign */

importScripts('../vendor/RDKit_minimal.js', 'chem.js', 'decompose.js', 'design.js');

let RD = null;
let LIB = null;
let cancelled = false;

function post(type, payload, id) { self.postMessage(Object.assign({ type, id }, payload)); }

async function init(id) {
  // Inside a worker, Emscripten resolves the .wasm against the worker's own
  // URL, not against the script importScripts pulled in -- so without this it
  // looks for js/RDKit_minimal.wasm and gets a 404.
  RD = await initRDKitModule({ locateFile: f => '../vendor/' + f });
  LASChem.setRDKit(RD);
  LASDecompose.setRDKit(RD);
  const res = await fetch('../library.json');
  LIB = await res.json();
  LASDesign.setLibrary(LIB);

  // The pairing table and the model are what turn "this linker is popular"
  // into "this linker has been put with this ligand, against these targets,
  // and here is how those degraders did".
  let pairs = null, model = null;
  try { pairs = await (await fetch('../pairs.json')).json(); } catch (e) { pairs = null; }
  try { model = await (await fetch('../model.json')).json(); } catch (e) { model = null; }
  if (pairs) LASDesign.setPairs(pairs);
  if (model) LASDesign.setModel(model);
  const chemotypes = {};
  for (const l of LIB.linkers) chemotypes[l.cls] = (chemotypes[l.cls] || 0) + 1;
  const families = {};
  for (const e of LIB.e3s) families[e.family] = (families[e.family] || 0) + 1;
  post('ready', {
    counts: {
      warheads: LIB.warheads.length,
      linkers: LIB.linkers.length,
      e3s: LIB.e3s.length,
      degraders: LIB.degraders,
      space: LIB.space,
    },
    chemotypes,
    families,
    e3s: LIB.e3s.map((e, i) => ({ i, name: e.name, family: e.family, n: e.n, a2: e.a2, s: e.s })),
    spans: LIB.linkers.reduce((acc, l) => {
      if (l.span === null || l.span === undefined) return acc;
      acc[0] = Math.min(acc[0], l.span); acc[1] = Math.max(acc[1], l.span); return acc;
    }, [999, 0]),
    targets: pairs ? LASDesign.targetList().slice(0, 300) : [],
    corpus: pairs ? { entries: pairs.entries, decomposed: pairs.entries_decomposed,
                      provenance: pairs.provenance } : null,
    model: model ? { auroc: model.auroc, n: model.n_entries, highRate: model.high_rate,
                     caveat: model.caveat, targets: (model.within_target || []).map(w => w.target) } : null,
  }, id);
}

/* Drawing: the page shows structures, so the worker returns SVG strings.
 * Highlights colour each piece, which is how a reader sees where the linker
 * stops and the ligand starts. */
const PIECE_RGB = [[0.30, 0.55, 0.96], [0.88, 0.57, 0.18], [0.61, 0.48, 0.83]];

function highlightsFor(mol, pieces) {
  const atoms = {}, bonds = {};
  pieces.forEach((piece, i) => {
    if (!piece) return;
    const frag = piece.replace(/\[\*:\d\]/g, '[#0,#1,*]');
    let q = null;
    try { q = RD.get_qmol(frag); } catch (e) { return; }
    if (!q) return;
    let res = null;
    try { res = JSON.parse(mol.get_substruct_match(q)); } catch (e) { res = null; }
    q.delete();
    if (!res || !res.atoms) return;
    res.atoms.forEach(a => { if (!(a in atoms)) atoms[a] = PIECE_RGB[i]; });
    (res.bonds || []).forEach(b => { if (!(b in bonds)) bonds[b] = PIECE_RGB[i]; });
  });
  return { atoms, bonds };
}

function draw(smiles, pieces, width, height) {
  let mol = null;
  try { mol = RD.get_mol(smiles); } catch (e) { return null; }
  if (!mol || !mol.is_valid()) { mol && mol.delete(); return null; }
  const w = Math.min(920, Math.max(320, width || 760));
  const h = height || Math.round(w * 0.42);
  let svg = null;
  try {
    const hl = (pieces && pieces.length) ? highlightsFor(mol, pieces) : { atoms: {}, bonds: {} };
    const details = {
      width: w, height: h, bondLineWidth: 1.1, addStereoAnnotation: false,
      backgroundColour: [0.965, 0.957, 0.937, 1],
      highlightColour: [0.85, 0.85, 0.85],
      atoms: Object.keys(hl.atoms).map(Number),
      bonds: Object.keys(hl.bonds).map(Number),
      highlightAtomColors: hl.atoms,
      highlightBondColors: hl.bonds,
    };
    svg = mol.get_svg_with_highlights(JSON.stringify(details));
  } catch (e) {
    try { svg = mol.get_svg(w, h); } catch (e2) { svg = null; }
  }
  mol.delete();
  // The page sizes drawings with CSS, so the fixed attributes come off.
  return svg ? svg.replace(/<svg([^>]*?)\swidth='[^']*'/, '<svg$1').replace(/<svg([^>]*?)\sheight='[^']*'/, '<svg$1') : null;
}

/* Filter the linker shelf the way a chemist asks for it. */
function selectLinkers(filter) {
  const f = filter || {};
  return LIB.linkers.filter(l => {
    if (f.chemotypes && f.chemotypes.length && f.chemotypes.indexOf(l.cls) === -1) return false;
    if (f.spanMin !== undefined && l.span !== null && l.span < f.spanMin) return false;
    if (f.spanMax !== undefined && l.span !== null && l.span > f.spanMax) return false;
    if (f.minUses !== undefined && l.n < f.minUses) return false;
    return true;
  });
}

/* "Only linkers somebody has used against my target" -- the filter a chemist
 * reaches for first, and the one a per-piece count cannot support. */
function restrictToTarget(linkers, options) {
  const target = options && options.target;
  if (!target) return linkers;
  const keys = LASDesign.linkersForTarget(target);
  if (!keys || !keys.size) return linkers;
  const kept = linkers.filter(l => LASDesign.linkerMatchesTarget(l.s, keys));
  return kept.length ? kept : linkers;
}

function selectE3s(indices) {
  if (!indices || !indices.length) return LIB.e3s;
  return indices.map(i => LIB.e3s[i]).filter(Boolean);
}

/* Build rows for a set of (linker, E3) pairs against one warhead, reporting
 * progress and stopping if the page asks it to. */
function ensurePairIndexes(id) {
  for (const kind of ['e3s', 'linkers']) {
    if (LASDesign.pairIndexReady(kind)) continue;
    post('progress', { phase: 'matching the shelf against the pairing table', done: 0, total: 1 }, id);
    LASDesign.buildPairIndex(kind);
  }
}

function runPairs(warhead, pairs, options, id, funnel) {
  const rows = [];
  const limit = options.limit || 400;
  const target = options.target || null;
  let built = 0, refusedUnrepairable = 0;
  for (let i = 0; i < pairs.length && rows.length < limit; i++) {
    if (cancelled) break;
    const { linker, e3 } = pairs[i];
    const row = LASDesign.buildRow(warhead, linker.s, e3.s, {
      repair: options.repair !== false,
      synthesis: true,
    });
    if (!row.ok) { refusedUnrepairable++; continue; }
    if (options.hideAlerts && row.alerts.length) continue;
    row.linkerClass = linker.cls;
    row.linkerSpan = linker.span;
    row.linkerName = linker.name || null;
    row.linkerUses = linker.n;
    row.e3Name = e3.name || null;
    row.e3Family = e3.family;
    row.e3Uses = e3.n;

    // Pairing precedent, and what happened to the degraders that used it.
    row.pair = LASDesign.pairing(row.linker, row.e3);
    row.linkerRecord = LASDesign.pieceRecord(row.linker, 'linkers');
    row.score = LASDesign.score(row, { chemotype: linker.cls, span: linker.span,
                                       rotatable: linker.rot }, e3.family);
    if (target && row.pair) {
      const hit = (row.pair.targets || []).find(t => t[0] === target);
      row.pairOnTarget = hit ? hit[1] : 0;
    }
    rows.push(row);
    built++;
    if (i % 25 === 0) {
      post('progress', { done: i + 1, total: pairs.length, built, phase: 'assembling' }, id);
    }
  }
  const ranked = LASDesign.rank(rows);
  post('result', {
    rows: ranked,
    funnel: Object.assign({}, funnel, {
      assembled: built,
      refused_unrepairable: refusedUnrepairable,
      shown: ranked.length,
      truncated: rows.length >= limit,
    }),
  }, id);
}

self.onmessage = async function (ev) {
  const msg = ev.data || {};
  const id = msg.id;
  try {
    if (msg.type === 'cancel') { cancelled = true; return; }
    cancelled = false;

    if (msg.type === 'init') return await init(id);

    if (msg.type === 'decompose') {
      const d = LASDecompose.decompose(msg.smiles);
      if (!d) {
        post('result', { decomposition: null, reason: whyNot(msg.smiles) }, id);
        return;
      }
      for (const kind of ['warheads', 'linkers', 'e3s']) {
        if (!LASDesign.indexReady(kind)) {
          post('progress', { phase: 'indexing ' + kind, done: 0, total: 1 }, id);
          LASDesign.buildIndex(kind);
        }
      }
      ensurePairIndexes(id);
      post('result', {
        decomposition: d,
        pair: LASDesign.pairing(d.linker, d.e3),
        linkerRecord: LASDesign.pieceRecord(d.linker, 'linkers'),
        warheadRecord: LASDesign.pieceRecord(d.warhead, 'warheads'),
        e3Record: LASDesign.pieceRecord(d.e3, 'e3s'),
        precedent: {
          warhead: LASDesign.precedent(d.warhead, 'warheads'),
          linker: LASDesign.precedent(d.linker, 'linkers'),
          e3: LASDesign.precedent(d.e3, 'e3s'),
        },
        linkerDescriptors: describeLinker(d.linker),
        synthesis: LASDesign.synthesis(d.warhead, d.linker, d.e3),
        svg: draw(msg.smiles, [d.warhead, d.linker, d.e3], msg.width, 300),
        properties: LASChem.properties(msg.smiles),
        developability: (function () {
          const p = LASChem.properties(msg.smiles);
          return p ? LASChem.developability(p) : null;
        })(),
      }, id);
      return;
    }

    if (msg.type === 'scan') {
      // One warhead, one E3 ligand, the whole linker shelf that matches the
      // filter.  This is the linker walk: everything else is held fixed.
      ensurePairIndexes(id);
      const linkers = restrictToTarget(selectLinkers(msg.filter), msg.options);
      const e3 = msg.e3Smiles ? { s: msg.e3Smiles, name: msg.e3Name || null, family: msg.e3Family || '', n: msg.e3Uses || 0, a2: msg.e3A2 || '?' } : null;
      const e3s = e3 ? [e3] : selectE3s(msg.e3Indices);
      const warheadEl = LASChem.SYMBOL[LASChem.attachmentAtoms(msg.warhead)[1]] || '?';
      const pairs = LASDesign.attachmentSurvivors(warheadEl, linkers, e3s);
      runPairs(msg.warhead, pairs, msg.options || {}, id, {
        raw: linkers.length * e3s.length,
        attachment: pairs.length,
        linkers: linkers.length,
        e3s: e3s.length,
      });
      return;
    }

    if (msg.type === 'enumerate') {
      ensurePairIndexes(id);
      const linkers = restrictToTarget(selectLinkers(msg.filter), msg.options);
      const e3s = selectE3s(msg.e3Indices);
      const warheadEl = LASChem.SYMBOL[LASChem.attachmentAtoms(msg.warhead)[1]] || '?';
      const pairs = LASDesign.attachmentSurvivors(warheadEl, linkers, e3s);
      // Rank the cheap descriptors before building molecules, so a capped run
      // spends its budget on pieces that have actually been used.
      pairs.sort((a, b) => (b.linker.n + b.e3.n) - (a.linker.n + a.e3.n));
      runPairs(msg.warhead, pairs, msg.options || {}, id, {
        raw: linkers.length * e3s.length,
        attachment: pairs.length,
        linkers: linkers.length,
        e3s: e3s.length,
      });
      return;
    }

    if (msg.type === 'draw') {
      post('result', { svg: draw(msg.smiles, msg.pieces, msg.width, msg.height) }, id);
      return;
    }

    if (msg.type === 'nearest') {
      const hits = LASDesign.nearest(msg.smiles, msg.kind, msg.topN || 5, p => {
        post('progress', { phase: 'comparing', done: Math.round(p * 100), total: 100 }, id);
      });
      post('result', { nearest: hits.map(h => ({ similarity: h.similarity, item: h.item })) }, id);
      return;
    }

    post('error', { message: 'unknown request: ' + msg.type }, id);
  } catch (err) {
    post('error', { message: String(err && err.message || err) }, id);
  }
};

function describeLinker(linker) {
  const hit = LIB.linkers.find(l => l.s === linker);
  if (hit) return { chemotype: hit.cls, span: hit.span, rotatable: hit.rot, fromLibrary: true };
  // A linker the corpus has not seen still needs its descriptors, and the
  // chemotype tests are the same ones src/lasprotacs/linkers.py applies.
  const probe = sma => LASChem.withMol(linker, m =>
    JSON.parse(m.get_substruct_matches(LASChem.qmol(sma)) || '[]').length) || 0;
  let cls = 'alkyl';
  if (probe('c1cn[n][n]1')) cls = 'triazole';
  else if (probe('[OX2;R0][CX4;R0][CX4;R0][OX2;R0]') >= 2) cls = 'PEG';
  else if (probe('[OX2;R0][CX4;R0][CX4;R0][OX2;R0]')) cls = 'short PEG';
  else if (probe('a')) cls = 'aryl';
  else if (probe('C#C')) cls = 'alkyne';
  else if (probe('[NX3;R][CX4;R]')) cls = 'saturated N-ring';
  else if (probe('[CX3](=O)[NX3]')) cls = 'amide/alkyl';
  else if (probe('[CX4;R0][OX2;R0][CX4;R0]')) cls = 'ether';
  const props = LASChem.properties(linker.replace(/\[\*:\d\]/g, '[H]'));
  return { chemotype: cls, span: null, rotatable: props ? props.rotb : null, fromLibrary: false };
}

/* Why a molecule did not decompose.  The residue is not random, and the
 * README lists what is in it, so the page says which case this looks like
 * instead of "failed". */
function whyNot(smiles) {
  let mol = null;
  try { mol = RD.get_mol(smiles); } catch (e) { return 'that is not a molecule RDKit can read'; }
  if (!mol || !mol.is_valid()) { mol && mol.delete(); return 'that is not a molecule RDKit can read'; }
  try {
    const fam = LASDecompose.identifyE3(mol);
    if (!fam) {
      return 'no recognised E3 ligand. Coverage is CRBN, VHL, IAP and MDM2 — the long tail ' +
        '(DCAF15, DCAF16, RNF114, KEAP1) is not in the library.';
    }
    return 'the ' + fam.name + ' ligand is recognised, but the three-piece cut did not land: ' +
      'this is usually a branched or peptidic linker, no linker at all (ligand bonded straight ' +
      'onto the warhead scaffold), or a macrocyclic or bivalent degrader.';
  } finally {
    mol.delete();
  }
}
