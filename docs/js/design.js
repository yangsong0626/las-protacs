/* What the bench does with the chemistry core: scan linkers, enumerate a
 * space, name the bond that has to be made, and say whether a piece has been
 * used before.
 *
 * Nothing here invents chemistry.  The attachment rule, the alerts and the
 * property bands all come from chem.js, which is a port of the Python
 * library; this file decides what to feed them and in what order.
 */
const LASDesign = (function () {
  const Chem = (typeof LASChem !== 'undefined') ? LASChem : (typeof require !== 'undefined' ? require('./chem.js') : null);

  let LIB = null;
  function setLibrary(lib) { LIB = lib; }
  function library() { return LIB; }

  // ------------------------------------------------------- synthesis handle
  /* What kind of carbon or heteroatom is this attachment point?  Asked with
   * SMARTS against the fragment itself, so the answer is RDKit's and not a
   * guess from the SMILES text. */
  function endProfile(fragment, label) {
    const iso = Chem.isotopeForm(fragment);
    const probe = sma => Chem.withMol(iso, m => {
      const res = JSON.parse(m.get_substruct_matches(Chem.qmol(sma)) || '[]');
      return res.length > 0;
    }) === true;
    const d = '[' + label + '*]';
    const el = Chem.attachmentAtoms(fragment)[label];
    return {
      element: Chem.SYMBOL[el] || '?',
      aromatic: probe(d + '[c,n,o,s]'),
      acyl: probe(d + '[CX3]=[OX1]'),
      sulfonyl: probe(d + '[SX4](=O)=O'),
      alkyne: probe(d + '[CX2]#[CX2]'),
      sp3: probe(d + '[CX4]'),
      ringAtom: probe(d + '[R]'),
      nh: probe(d + '[NX3;H1,H2]'),
      // An attachment nitrogen that already carries an acyl group one bond in
      // is an anilide or an amide: the bond a chemist forms is that amide,
      // not the N-aryl bond the decomposition cut.
      acylNeighbour: probe(d + '[NX3][CX3]=[OX1]'),
      poorHeteroaryl: probe(d + 'c1ncccc1') || probe(d + 'c1ccncc1') || probe(d + 'c1ncncc1'),
    };
  }

  /* Name the disconnection and the two reagents it needs.  A chemist reads
   * this before deciding whether a row is worth a slot, so it names the bond
   * and the coupling rather than scoring "synthesisability" out of ten. */
  function joinChemistry(a, b) {
    const pair = (x, y) => (x.element === 'C' ? [x, y] : [y, x]);
    const bond = a.element + '\u2013' + b.element;

    const acyl = a.acyl ? a : (b.acyl ? b : null);
    const other = acyl === a ? b : a;
    if (acyl && other.element === 'N') {
      return { bond, name: 'amide coupling', how: 'carboxylic acid + amine (HATU, EDC or T3P)' };
    }
    if (acyl && other.element === 'O') {
      return { bond, name: 'esterification', how: 'carboxylic acid + alcohol (Steglich); watch the ester in cells' };
    }
    if (acyl && other.element === 'C' && other.aromatic) {
      // An acyl carbon on an aromatic ring is a ketone, not an sp3 C-C bond.
      return { bond, name: 'aryl ketone',
               how: 'Friedel-Crafts acylation, or acid chloride + aryl organometallic; on a published ligand this ketone is usually bought, not formed here' };
    }
    const sulf = a.sulfonyl ? a : (b.sulfonyl ? b : null);
    if (sulf && (sulf === a ? b : a).element === 'N') {
      return { bond, name: 'sulfonamide formation', how: 'sulfonyl chloride + amine' };
    }
    if (a.alkyne || b.alkyne) {
      const aryl = a.alkyne ? b : a;
      if (aryl.aromatic) {
        return { bond, name: 'Sonogashira', how: 'terminal alkyne + aryl halide (Pd/Cu)' };
      }
      return { bond, name: 'alkyne alkylation', how: 'terminal alkyne + alkyl halide, or a pre-built alkyne linker' };
    }
    if (a.aromatic && b.aromatic && a.element === 'C' && b.element === 'C') {
      return { bond, name: 'Suzuki coupling', how: 'boronic acid or ester + aryl halide (Pd)' };
    }
    if ((a.aromatic && a.element === 'C' && b.element === 'N') ||
        (b.aromatic && b.element === 'C' && a.element === 'N')) {
      const arylSide = a.aromatic ? a : b;
      const nSide = a.aromatic ? b : a;
      // Pomalidomide and its relatives are acylated on the ring amine: the
      // N-aryl bond is part of the ligand you buy, and the bond being made is
      // the amide next to it.  Saying "Buchwald" here would send a chemist
      // after a coupling nobody runs.
      if (nSide.acylNeighbour) {
        return { bond, name: 'amide coupling, one bond in',
                 how: 'acylate the ligand amine with the linker acid; the N-aryl bond here is already in the ligand you buy' };
      }
      if (arylSide.poorHeteroaryl) {
        return { bond, name: 'SNAr', how: 'electron-poor heteroaryl halide + amine, base only' };
      }
      return { bond, name: 'Buchwald-Hartwig amination', how: 'aryl halide + amine (Pd), or SNAr if the ring is poor enough' };
    }
    if ((a.aromatic && b.element === 'O') || (b.aromatic && a.element === 'O')) {
      return { bond, name: 'aryl ether formation', how: 'phenol + aryl halide (SNAr or Cu/Pd)' };
    }
    const [c, h] = pair(a, b);
    if (c.element === 'C' && h.element === 'N') {
      return { bond, name: 'reductive amination or N-alkylation',
               how: 'aldehyde + amine (NaBH(OAc)3), or alkyl halide/mesylate + amine' };
    }
    if (c.element === 'C' && h.element === 'O') {
      return { bond, name: 'Williamson ether synthesis', how: 'alcohol + alkyl halide or mesylate' };
    }
    if (a.element === 'C' && b.element === 'C') {
      return { bond, name: 'C-C bond, sp3',
               how: 'usually built into the linker rather than formed at this join' };
    }
    return { bond, name: 'no standard disconnection', how: 'this bond is the reason the attachment rule refuses it' };
  }

  /* The two bonds a chemist has to make, plus anything the linker implies. */
  function synthesis(warhead, linker, e3) {
    const w1 = endProfile(warhead, 1), l1 = endProfile(linker, 1);
    const l2 = endProfile(linker, 2), e2 = endProfile(e3, 2);
    const notes = [];
    if (Chem.withMol(linker, m =>
      JSON.parse(m.get_substruct_matches(Chem.qmol('c1cn[n][n]1')) || '[]').length > 0) === true) {
      notes.push('the linker carries a triazole: that ring comes from a CuAAC on an azide/alkyne pair, before these two joins');
    }
    return {
      warheadJoin: joinChemistry(w1, l1),
      e3Join: joinChemistry(l2, e2),
      notes,
    };
  }

  // ------------------------------------------------------------- precedent
  /* How often a piece appears in the decomposed corpus.
   *
   * Piece-level only.  data/components.json ships a count per piece, not the
   * per-degrader table, so "has anyone made this exact warhead-linker-E3
   * pairing" is a question this data cannot answer, and the bench says so
   * rather than implying otherwise.
   *
   * Matching cannot be done on the shipped strings: the vendored RDKit.js and
   * the RDKit that wrote data/components.json canonicalise differently, so
   * the same piece has two spellings.  The index is therefore built by
   * re-canonicalising the shelf here, with a stereochemistry-free key
   * alongside it -- fragmenting a 1,4-disubstituted cyclohexane flips both
   * @/@@ tags, and a piece that came back from a decomposition can carry the
   * flipped spelling of a piece that is on the shelf. */
  const INDEX = {};

  function flatKey(smiles) {
    const bare = smiles.replace(/@/g, '').replace(/[/\\]/g, '');
    return Chem.canonicalFragment(bare);
  }

  function indexReady(kind) { return !!INDEX[kind]; }

  function buildIndex(kind, onProgress) {
    if (INDEX[kind]) return INDEX[kind];
    const shelf = (LIB && LIB[kind]) || [];
    const exact = new Map(), flat = new Map();
    for (let i = 0; i < shelf.length; i++) {
      const item = shelf[i];
      const c = Chem.canonicalFragment(item.s);
      if (c) exact.set(c, item);
      const f = flatKey(item.s);
      if (f && !flat.has(f)) flat.set(f, item);
      if (onProgress && i % 100 === 0) onProgress((i + 1) / shelf.length);
    }
    INDEX[kind] = { exact, flat };
    if (onProgress) onProgress(1);
    return INDEX[kind];
  }

  function precedent(smiles, kind) {
    if (!LIB) return null;
    const idx = INDEX[kind];
    if (!idx) return { known: null, n: 0, reason: 'index not built' };
    const c = Chem.canonicalFragment(smiles);
    let hit = c ? idx.exact.get(c) : undefined;
    let viaStereo = false;
    if (!hit) {
      const f = flatKey(smiles);
      hit = f ? idx.flat.get(f) : undefined;
      viaStereo = !!hit;
    }
    if (!hit) return { known: false, n: 0 };
    return {
      known: true,
      n: hit.n,
      share: LIB.degraders ? hit.n / LIB.degraders : null,
      name: hit.name || null,
      item: hit,
      stereoInsensitive: viaStereo,
    };
  }

  function fingerprint(smiles) {
    return Chem.withMol(smiles.replace(/\[\*:\d\]/g, '[H]'), m => m.get_morgan_fp(JSON.stringify({ radius: 2, nBits: 1024 })));
  }

  function tanimoto(a, b) {
    let both = 0, either = 0;
    for (let i = 0; i < a.length; i++) {
      const x = a[i] === '1', y = b[i] === '1';
      if (x && y) both++;
      if (x || y) either++;
    }
    return either ? both / either : 0;
  }

  /* Closest piece on the shelf to one the chemist brought, so a novel linker
   * can be read against the nearest thing somebody has already made. */
  function nearest(smiles, kind, topN, onProgress) {
    if (!LIB) return [];
    const fp = fingerprint(smiles);
    if (!fp) return [];
    const shelf = LIB[kind] || [];
    const scored = [];
    for (let i = 0; i < shelf.length; i++) {
      const other = shelf[i];
      if (other.s === smiles) continue;
      if (!other._fp) other._fp = fingerprint(other.s);
      if (!other._fp) continue;
      scored.push({ item: other, similarity: tanimoto(fp, other._fp) });
      if (onProgress && (i % 200 === 0)) onProgress(i / shelf.length);
    }
    scored.sort((x, y) => y.similarity - x.similarity);
    return scored.slice(0, topN || 5);
  }


  // ------------------------------------------------- pairings and activity
  /* data/components.json counts pieces; docs/pairs.json counts *pairings*,
   * built by decomposing the corpus entry by entry.  "Has anyone put this
   * linker with this E3 ligand, and against what" is a different question
   * from "is this linker popular", and it is the one a chemist asks. */
  let PAIRS = null;
  function setPairs(p) { PAIRS = p; }

  /* Matching a shelf piece to a key in the pair table is not string equality.
   *
   * Two things are in the way.  The shelf was cut out of PROTAC-8K's 3D
   * structures and this table out of the same release's SMILES, and they
   * disagree at the glutarimide carbon of every CRBN ligand -- a 3D structure
   * has a configuration whether or not the paper claimed one, and the corpus
   * leaves that centre unspecified in 3,705 entries against 2 that specify it.
   * And the RDKit that wrote the table canonicalises differently from the
   * RDKit.js vendored here, so even identical molecules are spelt differently.
   *
   * So the table's keys are re-canonicalised here, in this browser, both with
   * and without stereochemistry.  Built once per kind, lazily, because it
   * costs a few seconds for the 2,662 linkers. */
  const PAIR_INDEX = {};

  function buildPairIndex(kind, onProgress) {
    if (PAIR_INDEX[kind]) return PAIR_INDEX[kind];
    const src = (PAIRS && PAIRS[kind]) || {};
    const exact = new Map(), flat = new Map();
    const keys = Object.keys(src);
    for (let i = 0; i < keys.length; i++) {
      const k = keys[i];
      const c = Chem.canonicalFragment(k);
      if (c && !exact.has(c)) exact.set(c, k);
      const f = flatKey(k);
      if (f && !flat.has(f)) flat.set(f, k);
      if (onProgress && i % 200 === 0) onProgress((i + 1) / keys.length);
    }
    PAIR_INDEX[kind] = { exact, flat };
    if (onProgress) onProgress(1);
    return PAIR_INDEX[kind];
  }

  function pairIndexReady(kind) { return !!PAIR_INDEX[kind]; }

  /* Shelf spelling -> the spelling this table uses, or null. */
  function translate(smiles, kind) {
    const idx = PAIR_INDEX[kind];
    if (!idx) return null;
    const c = Chem.canonicalFragment(smiles);
    if (c && idx.exact.has(c)) return { key: idx.exact.get(c), exact: true };
    const f = flatKey(smiles);
    if (f && idx.flat.has(f)) return { key: idx.flat.get(f), exact: false };
    return null;
  }

  function pairing(linker, e3) {
    if (!PAIRS) return null;
    const l = translate(linker, 'linkers');
    const e = translate(e3, 'e3s');
    if (!l || !e) return { seen: 0 };
    const hit = PAIRS.linker_e3[l.key + '||' + e.key];
    if (!hit) return { seen: 0, stereoInsensitive: !(l.exact && e.exact) };
    return {
      seen: hit.n,
      high: hit.high || 0,
      low: hit.low || 0,
      targets: hit.targets || [],
      stereoInsensitive: !(l.exact && e.exact),
    };
  }

  function pieceRecord(smiles, kind) {
    if (!PAIRS) return null;
    const t = translate(smiles, kind);
    if (!t) return null;
    const rec = PAIRS[kind][t.key];
    return rec ? Object.assign({ stereoInsensitive: !t.exact }, rec) : null;
  }

  /* Shelf linkers the corpus has used against a named target. */
  function linkersForTarget(target) {
    if (!PAIRS) return null;
    const keys = new Set();
    for (const [smi, rec] of Object.entries(PAIRS.linkers)) {
      if ((rec.targets || []).some(t => t[0] === target)) keys.add(smi);
    }
    return keys;
  }

  function linkerMatchesTarget(smiles, keys) {
    if (!keys) return true;
    const t = translate(smiles, 'linkers');
    return !!(t && keys.has(t.key));
  }

  function targetList() {
    if (!PAIRS) return [];
    const counts = {};
    for (const rec of Object.values(PAIRS.linkers)) {
      for (const [t, n] of rec.targets || []) counts[t] = (counts[t] || 0) + n;
    }
    return Object.entries(counts).sort((a, b) => b[1] - a[1]);
  }

  // ------------------------------------------------------------- the model
  /* Standardise, then a logistic regression -- the same arithmetic
   * scripts/fit_degradation_model.py fitted, so no scikit-learn is needed
   * here.  What the number is worth is carried with it: on a target nobody
   * has degraded it separates high from low at AUROC 0.61, and the page says
   * so rather than printing a bare probability. */
  let MODEL = null;
  function setModel(m) { MODEL = m; }
  function model() { return MODEL; }

  function modelFeatures(row, linkerDesc, e3Family) {
    const p = row.properties;
    const capped = row.linker.replace(/\[\*:\d\]/g, '[H]');
    const lp = Chem.properties(capped);
    const linkerHeavy = lp ? lp.heavy : null;
    const f = {
      mw: p.mw, clogp: p.clogp, tpsa: p.tpsa, hbd: p.hbd, hba: p.hba,
      rotb: p.rotb, rings: p.rings, heavy: p.heavy,
      linker_span: linkerDesc && linkerDesc.span !== null && linkerDesc.span !== undefined
        ? linkerDesc.span : null,
      linker_rot: linkerDesc ? linkerDesc.rotatable : null,
      linker_heavy: linkerHeavy,
      linker_frac: (linkerHeavy !== null && p.heavy) ? linkerHeavy / p.heavy : null,
      is_vhl: e3Family === 'VHL' ? 1 : 0,
    };
    for (const c of (MODEL ? MODEL.chemotypes : [])) {
      f['cls_' + c.replace(/ /g, '_').replace(/\//g, '_')] =
        (linkerDesc && linkerDesc.chemotype === c) ? 1 : 0;
    }
    return f;
  }

  function score(row, linkerDesc, e3Family) {
    if (!MODEL) return null;
    const f = modelFeatures(row, linkerDesc, e3Family);
    let z = MODEL.intercept;
    for (let i = 0; i < MODEL.features.length; i++) {
      const name = MODEL.features[i];
      let v = f[name];
      // A missing descriptor falls back to the training mean, which leaves
      // that feature contributing nothing rather than guessing a value.
      if (v === null || v === undefined || !isFinite(v)) v = MODEL.mean[i];
      z += MODEL.coef[i] * (v - MODEL.mean[i]) / MODEL.scale[i];
    }
    return 1 / (1 + Math.exp(-z));
  }

  /* What the score is worth for this chemist's target. */
  function scoreQuality(target) {
    if (!MODEL) return null;
    const hit = target && (MODEL.within_target || []).find(w => w.target === target);
    if (hit) {
      return { auroc: hit.auroc, n: hit.n, basis: 'within ' + target,
               note: 'measured on ' + hit.n + ' labelled ' + target + ' degraders' };
    }
    const g = MODEL.auroc.target;
    return { auroc: g.mean, sd: g.sd, basis: 'held-out targets',
             note: 'this target is not one the corpus has labelled data for' };
  }

  // ------------------------------------------------------------ the funnel
  /* Element pairs decide the attachment rule, so a cross product can be
   * filtered before a single molecule is built -- the same factorisation the
   * README's exact count relies on. */
  function attachmentSurvivors(warheadEl, linkers, e3s) {
    const ok = (x, y) => x === 'C' || y === 'C';
    const out = [];
    for (const l of linkers) {
      if (!ok(warheadEl, l.a1)) continue;
      for (const e of e3s) {
        if (!ok(l.a2, e.a2)) continue;
        out.push({ linker: l, e3: e });
      }
    }
    return out;
  }

  /* Build and score one design.  Returns a row, or a refusal with the repair
   * if the join is one atom from legal. */
  function buildRow(warhead, linker, e3, options) {
    const opts = options || {};
    const reason = Chem.attachmentReason(warhead, linker, e3);
    if (reason) {
      const fix = opts.repair === false ? null : Chem.repairAttachment(warhead, linker, e3);
      if (!fix) return { ok: false, refused: reason, repair: null };
      const smi = Chem.assemble(warhead, fix.linker, e3);
      if (!smi) return { ok: false, refused: reason, repair: null };
      const row = scoreRow(warhead, fix.linker, e3, smi, opts);
      row.repairedFrom = linker;
      row.repairNote = fix.changed;
      row.refused = reason;
      return row;
    }
    const smi = Chem.assemble(warhead, linker, e3);
    if (!smi) return { ok: false, refused: 'the pieces did not assemble', repair: null };
    return scoreRow(warhead, linker, e3, smi, opts);
  }

  function scoreRow(warhead, linker, e3, smiles, opts) {
    const props = Chem.properties(smiles);
    if (!props) return { ok: false, refused: 'the product would not parse', repair: null };
    const row = {
      ok: true,
      smiles,
      warhead, linker, e3,
      properties: props,
      developability: Chem.developability(props),
      flags: Chem.flags(props),
      alerts: Chem.newAlerts(smiles, [warhead, linker, e3]),
    };
    if (opts.synthesis !== false) row.synthesis = synthesis(warhead, linker, e3);
    return row;
  }

  /* Rank by closeness to active-degrader space, alerts last.  A molecule with
   * an alert is not ranked above one without, whatever its properties say. */
  function rank(rows) {
    return rows.slice().sort((a, b) => {
      const aa = (a.alerts || []).length, ba = (b.alerts || []).length;
      if (aa !== ba) return aa - ba;
      const ar = a.refused ? 1 : 0, br = b.refused ? 1 : 0;
      if (ar !== br) return ar - br;
      return b.developability - a.developability;
    });
  }

  // --------------------------------------------------------------- exports
  function toCSV(rows) {
    const head = ['smiles', 'mw', 'clogp', 'tpsa', 'hbd', 'hba', 'rotb', 'rings', 'heavy',
      'developability', 'alerts', 'flags', 'warhead_join', 'e3_join', 'linker', 'linker_class',
      'linker_span', 'e3', 'repaired_from', 'repair'];
    const esc = v => {
      const s = v === null || v === undefined ? '' : String(v);
      return /[",\n]/.test(s) ? '"' + s.replace(/"/g, '""') + '"' : s;
    };
    const lines = [head.join(',')];
    for (const r of rows) {
      if (!r.ok) continue;
      const p = r.properties;
      lines.push([
        r.smiles, p.mw, p.clogp, p.tpsa, p.hbd, p.hba, p.rotb, p.rings, p.heavy,
        r.developability, (r.alerts || []).join('; '), (r.flags || []).join('; '),
        r.synthesis ? r.synthesis.warheadJoin.name : '',
        r.synthesis ? r.synthesis.e3Join.name : '',
        r.linker, r.linkerClass || '', r.linkerSpan === undefined ? '' : r.linkerSpan,
        r.e3, r.repairedFrom || '', r.repairNote || '',
      ].map(esc).join(','));
    }
    return lines.join('\n');
  }

  function toSMI(rows) {
    return rows.filter(r => r.ok).map((r, i) => r.smiles + '\tdesign_' + (i + 1)).join('\n');
  }

  return {
    setLibrary, library,
    endProfile, joinChemistry, synthesis,
    precedent, buildIndex, indexReady, nearest, fingerprint, tanimoto,
    setPairs, pairing, pieceRecord, buildPairIndex, pairIndexReady,
    linkersForTarget, linkerMatchesTarget, targetList,
    setModel, model, score, scoreQuality,
    attachmentSurvivors, buildRow, scoreRow, rank,
    toCSV, toSMI,
  };
})();

if (typeof module !== 'undefined' && module.exports) module.exports = LASDesign;
