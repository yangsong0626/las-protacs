/* The design bench: UI only.  Every molecule is built, scored and drawn in
 * the worker (js/engine.js); this file collects what the chemist asked for,
 * sends it, and renders what comes back. */
(function () {
  const $ = id => document.getElementById(id);
  const el = (tag, cls, text) => {
    const n = document.createElement(tag);
    if (cls) n.className = cls;
    if (text !== undefined) n.textContent = text;
    return n;
  };
  const fmtInt = n => (n === null || n === undefined ? '—' : n.toLocaleString('en-US'));

  const state = {
    mode: 'lead',
    warhead: null,
    e3: null,            // {s, name, family, n, a2}
    decomposition: null,
    rows: [],
    sort: { key: 'developability', dir: -1 },
    lib: null,
    busy: false,
    target: null,
    targets: null,
    model: null,
  };

  // ------------------------------------------------------------ the worker
  const worker = new Worker('js/engine.js');
  let nextId = 1;
  const pending = new Map();

  worker.onmessage = ev => {
    const m = ev.data || {};
    const entry = pending.get(m.id);
    if (!entry) return;
    if (m.type === 'progress') { entry.onProgress && entry.onProgress(m); return; }
    pending.delete(m.id);
    if (m.type === 'error') entry.reject(new Error(m.message));
    else entry.resolve(m);
  };
  worker.onerror = e => {
    status('the chemistry engine failed to start: ' + (e.message || 'unknown error'), true);
  };

  function ask(type, payload, onProgress) {
    const id = nextId++;
    return new Promise((resolve, reject) => {
      pending.set(id, { resolve, reject, onProgress });
      worker.postMessage(Object.assign({ type, id }, payload || {}));
    });
  }

  function status(text, bad) {
    const s = $('status');
    s.textContent = text || '';
    s.classList.toggle('bad', !!bad);
  }

  // ------------------------------------------------------------- the shelf
  function renderFilters(ready) {
    state.lib = ready;
    const box = $('chemotypes');
    box.textContent = '';
    const order = Object.keys(ready.chemotypes).sort((a, b) => ready.chemotypes[b] - ready.chemotypes[a]);
    for (const cls of order) {
      const chip = el('label', 'chip-toggle');
      const cb = el('input');
      cb.type = 'checkbox'; cb.value = cls; cb.checked = true;
      chip.appendChild(cb);
      chip.appendChild(el('span', null, cls));
      chip.appendChild(el('b', null, fmtInt(ready.chemotypes[cls])));
      box.appendChild(chip);
    }

    const lo = Math.max(0, ready.spans[0]), hi = ready.spans[1];
    $('span-min').min = lo; $('span-min').max = hi; $('span-min').value = lo;
    $('span-max').min = lo; $('span-max').max = hi; $('span-max').value = hi;
    syncSpan();

    const picker = $('e3-picker');
    picker.textContent = '';
    const byFamily = {};
    for (const e of ready.e3s) (byFamily[e.family] = byFamily[e.family] || []).push(e);
    for (const fam of Object.keys(byFamily).sort()) {
      const group = el('div', 'e3-group');
      const head = el('div', 'e3-group-head');
      head.appendChild(el('span', null, fam));
      head.appendChild(el('b', null, byFamily[fam].length + ' ligand' + (byFamily[fam].length === 1 ? '' : 's')));
      group.appendChild(head);
      byFamily[fam].sort((a, b) => b.n - a.n).slice(0, 8).forEach((e, rank) => {
        const row = el('label', 'e3-option');
        const cb = el('input');
        cb.type = 'checkbox'; cb.value = e.i; cb.checked = rank < 2;
        row.appendChild(cb);
        row.appendChild(el('span', 'e3-name', e.name || ('ligand, ' + e.n + ' uses')));
        row.appendChild(el('span', 'e3-uses', fmtInt(e.n)));
        group.appendChild(row);
      });
      picker.appendChild(group);
    }

    $('library-note').textContent =
      fmtInt(ready.counts.linkers) + ' linkers and ' + fmtInt(ready.counts.e3s) +
      ' E3 ligands, cut out of ' + fmtInt(ready.counts.degraders) + ' real degraders';

    // Targets, so the shelf can be narrowed to what has been used against the
    // protein in front of the chemist.
    const list = $('target-options');
    list.textContent = '';
    for (const [name, n] of ready.targets || []) {
      const opt = el('option');
      opt.value = name;
      opt.label = name + ' \u00b7 ' + fmtInt(n) + ' uses';
      list.appendChild(opt);
    }
    state.targets = new Set((ready.targets || []).map(t => t[0]));
    if (ready.corpus) {
      $('corpus-note').textContent =
        'Pairings come from ' + fmtInt(ready.corpus.decomposed) + ' corpus entries that ' +
        'decomposed cleanly, each carrying its target protein, its E3 ligase and, for ' +
        '1,502 of them, whether the degrader worked.';
    }
    state.model = ready.model;
    if (ready.model) {
      const a = ready.model.auroc;
      $('model-note').textContent =
        'Degradation model: logistic regression on ' + fmtInt(ready.model.n) +
        ' labelled entries. On a target nobody has degraded it separates high from low ' +
        'at AUROC ' + a.target.mean.toFixed(2) + ' \u2014 a weak prior, not a prediction. ' +
        'A random split would flatter it to ' + a.random.mean.toFixed(2) + '.';
    } else {
      $('model-note').textContent = 'No degradation model loaded.';
    }
  }

  function chosenChemotypes() {
    return [...document.querySelectorAll('#chemotypes input:checked')].map(c => c.value);
  }
  function chosenE3Indices() {
    return [...document.querySelectorAll('#e3-picker input:checked')].map(c => Number(c.value));
  }
  function currentFilter() {
    return {
      chemotypes: chosenChemotypes(),
      spanMin: Number($('span-min').value),
      spanMax: Number($('span-max').value),
      minUses: Number($('min-uses').value) || 0,
    };
  }
  function syncSpan() {
    const a = Number($('span-min').value), b = Number($('span-max').value);
    if (a > b) $('span-min').value = b;
    $('span-readout').textContent = $('span-min').value + '–' + $('span-max').value + ' bonds';
  }

  // ------------------------------------------------------------- the input
  /* Both degrader examples are assembled from pieces the corpus actually
   * carries, so the precedent they report is the corpus's own: (S)-JQ1, the
   * configuration 56 degraders use, rather than the (R) enantiomer that
   * appears twice. */
  const EXAMPLES = {
    'a BRD4 \u2013 CRBN degrader (JQ1 + PEG + pomalidomide)':
      'Cc1sc2c(c1C)C(c1ccc(Cl)cc1)=N[C@@H](CCOCCOCCOCCOCCNc1cccc3c1C(=O)N([C@@H]1CCC(=O)NC1=O)C3=O)c1nnc(C)n1-2',
    'a BRD4 \u2013 VHL degrader (JQ1 + PEG + VH032)':
      'Cc1ncsc1-c1ccc(CNC(=O)[C@@H]2C[C@@H](O)CN2C(=O)[C@@H](NC(=O)COCCOCCOCCNC(=O)[C@@H]2N=C(c3ccc(Cl)cc3)c3c(sc(C)c3C)-n3c(C)nnc32)C(C)(C)C)cc1',
    'a warhead with an exit vector': 'CC(=O)c1c(C)c2cnc(Nc3ccc([*:1])cn3)nc2n(C2CCCC2)c1=O',
  };

  function renderExamples() {
    const box = $('examples');
    for (const label of Object.keys(EXAMPLES)) {
      const b = el('button', 'link', label);
      b.type = 'button';
      b.addEventListener('click', () => {
        $('smiles-input').value = EXAMPLES[label];
        setMode(EXAMPLES[label].indexOf('[*:1]') !== -1 ? 'warhead' : 'lead');
        analyse();
      });
      box.appendChild(b);
    }
  }

  function setMode(mode) {
    state.mode = mode;
    document.querySelectorAll('.mode-option').forEach(n => {
      n.classList.toggle('on', n.dataset.mode === mode);
      const input = n.querySelector('input');
      if (input) input.checked = n.dataset.mode === mode;
    });
    $('input-hint').textContent = mode === 'lead'
      ? 'Paste a whole degrader. It gets cut into warhead / linker / E3 ligand, and the linker is what the scan varies.'
      : 'Paste a warhead with an exit vector marked as [*:1] — the atom the linker will be bonded to.';
    $('btn-analyse').textContent = mode === 'lead' ? 'Decompose' : 'Check warhead';
  }

  // --------------------------------------------------------------- report
  function precedentLine(p, noun) {
    if (!p) return '';
    if (p.known === false) {
      return 'this ' + noun + ' is not in the corpus — nobody has used it in a degrader that the ' +
        'decomposition recovered';
    }
    const share = p.share ? ' (' + (100 * p.share).toFixed(1) + '% of the corpus)' : '';
    return 'used in ' + fmtInt(p.n) + ' degrader' + (p.n === 1 ? '' : 's') + share +
      (p.name ? ' — ' + p.name : '');
  }

  async function analyse() {
    const smiles = $('smiles-input').value.trim();
    if (!smiles) { status('paste a SMILES first'); return; }
    $('report').hidden = true;
    $('results-card').hidden = true;

    if (state.mode === 'warhead') {
      if (smiles.indexOf('[*:1]') === -1) {
        status('a warhead needs its exit vector marked as [*:1] — that is the atom the linker bonds to', true);
        return;
      }
      status('checking the warhead…');
      const res = await ask('draw', { smiles: smiles.replace('[*:1]', '[*:1]'), pieces: [], width: 760, height: 220 });
      if (!res.svg) { status('RDKit could not read that SMILES', true); return; }
      state.warhead = smiles;
      state.decomposition = null;
      state.e3 = null;
      renderWarheadReport(smiles, res.svg);
      status('');
      $('btn-run').disabled = false;
      $('run-label').textContent = 'Enumerate linkers \u00d7 E3 ligands';
      return;
    }

    status('decomposing…');
    const res = await ask('decompose', { smiles, width: 760 }, p => status(p.phase + '…'));
    if (!res.decomposition) {
      status('that did not decompose. ' + (res.reason || ''), true);
      return;
    }
    state.decomposition = res.decomposition;
    state.warhead = res.decomposition.warhead;
    state.e3 = {
      s: res.decomposition.e3,
      name: res.precedent.e3 && res.precedent.e3.name,
      family: res.decomposition.e3_family,
      n: (res.precedent.e3 && res.precedent.e3.n) || 0,
      a2: null,
    };
    renderLeadReport(res);
    status('');
    $('btn-run').disabled = false;
    $('run-label').textContent = 'Scan linkers against this warhead and E3 ligand';
  }

  function pieceCard(label, colour, smiles, name, note) {
    const card = el('div', 'piece-card');
    const head = el('div', 'piece-head');
    const dot = el('i'); dot.style.background = colour;
    head.appendChild(dot);
    head.appendChild(el('span', null, label));
    card.appendChild(head);
    card.appendChild(el('div', 'piece-name', name || '—'));
    if (note) card.appendChild(el('div', 'piece-note', note));
    const smi = el('code', 'piece-smiles', smiles);
    card.appendChild(smi);
    return card;
  }

  function renderLeadReport(res) {
    const d = res.decomposition, p = res.precedent, syn = res.synthesis;
    const box = $('report-body');
    box.textContent = '';

    const drawing = el('div', 'drawing');
    drawing.innerHTML = res.svg || '';
    box.appendChild(drawing);

    const pieces = el('div', 'piece-grid');
    pieces.appendChild(pieceCard('warhead', 'var(--warhead)', d.warhead,
      (p.warhead && p.warhead.name) || 'unassigned', precedentLine(p.warhead, 'warhead')));
    const ld = res.linkerDescriptors || {};
    pieces.appendChild(pieceCard('linker', 'var(--linker)', d.linker,
      ld.chemotype + (ld.span ? ', spans ' + ld.span + ' bonds' : ''), precedentLine(p.linker, 'linker')));
    pieces.appendChild(pieceCard('E3 ligand', 'var(--e3)', d.e3,
      (p.e3 && p.e3.name) || d.e3_anchor, d.e3_family + ' — ' + precedentLine(p.e3, 'ligand')));
    box.appendChild(pieces);

    box.appendChild(synthesisBlock(syn));
    if (res.pair) {
      box.appendChild(precedentBlock({
        pair: res.pair, linkerRecord: res.linkerRecord, score: null,
      }));
    }

    if (res.properties) {
      const props = el('div', 'inline-props');
      props.appendChild(el('span', null, 'MW ' + res.properties.mw));
      props.appendChild(el('span', null, 'cLogP ' + res.properties.clogp));
      props.appendChild(el('span', null, 'TPSA ' + res.properties.tpsa));
      props.appendChild(el('span', null, res.properties.rotb + ' rot. bonds'));
      props.appendChild(el('span', 'dev', 'developability ' + res.developability));
      box.appendChild(props);
    }

    $('report-title').textContent = 'Your lead, cut into three';
    $('report').hidden = false;
  }

  function renderWarheadReport(smiles, svg) {
    const box = $('report-body');
    box.textContent = '';
    const drawing = el('div', 'drawing');
    drawing.innerHTML = svg;
    box.appendChild(drawing);
    const note = el('p', 'note',
      'The exit vector is the atom marked [*:1]. Every design below bonds a linker to it; ' +
      'the warhead itself is never edited, because its exit vector is part of the pharmacophore.');
    box.appendChild(note);

    const actions = el('div', 'inline-props');
    const btn = el('button', 'link', 'Closest warheads in the corpus');
    btn.type = 'button';
    btn.addEventListener('click', async () => {
      btn.disabled = true;
      status('comparing against 990 warheads…');
      const r = await ask('nearest', { smiles, kind: 'warheads', topN: 5 },
        p => status('comparing… ' + p.done + '%'));
      status('');
      const list = el('ul', 'nearest');
      for (const h of r.nearest) {
        const li = el('li');
        li.appendChild(el('b', null, (h.similarity * 100).toFixed(0) + '%'));
        li.appendChild(el('span', null, ' ' + (h.item.name || 'unassigned') +
          ' — used in ' + fmtInt(h.item.n) + ' degraders'));
        li.appendChild(el('code', null, h.item.s));
        list.appendChild(li);
      }
      box.appendChild(list);
      btn.remove();
    });
    actions.appendChild(btn);
    box.appendChild(actions);

    $('report-title').textContent = 'Your warhead';
    $('report').hidden = false;
  }

  function synthesisBlock(syn) {
    const wrap = el('div', 'synthesis');
    wrap.appendChild(el('div', 'synthesis-head', 'The two bonds somebody has to make'));
    for (const [label, join] of [['warhead \u2013 linker', syn.warheadJoin], ['linker \u2013 E3', syn.e3Join]]) {
      const row = el('div', 'synthesis-row');
      row.appendChild(el('span', 'sy-where', label));
      row.appendChild(el('span', 'sy-bond', join.bond));
      row.appendChild(el('span', 'sy-name', join.name));
      row.appendChild(el('span', 'sy-how', join.how));
      wrap.appendChild(row);
    }
    for (const n of syn.notes || []) wrap.appendChild(el('div', 'synthesis-note', n));
    return wrap;
  }

  // ----------------------------------------------------------------- a run
  async function run() {
    if (state.busy || !state.warhead) return;
    state.busy = true;
    $('btn-run').disabled = true;
    $('results-card').hidden = false;
    $('results-body').textContent = '';
    $('funnel-readout').textContent = '';

    const target = $('target').value.trim();
    const options = {
      limit: Number($('limit').value) || 300,
      repair: $('allow-repair').checked,
      hideAlerts: $('hide-alerts').checked,
      target: ($('only-target').checked && target) ? target : null,
    };
    state.target = target || null;
    const filter = currentFilter();
    const payload = { warhead: state.warhead, filter, options };

    let res;
    try {
      if (state.mode === 'lead' && state.e3 && !$('all-e3').checked) {
        res = await ask('scan', Object.assign({
          e3Smiles: state.e3.s, e3Name: state.e3.name, e3Family: state.e3.family, e3Uses: state.e3.n,
        }, payload), onRunProgress);
      } else {
        res = await ask('enumerate', Object.assign({ e3Indices: chosenE3Indices() }, payload), onRunProgress);
      }
    } catch (err) {
      status('the run failed: ' + err.message, true);
      state.busy = false; $('btn-run').disabled = false;
      return;
    }

    state.rows = res.rows;
    renderFunnel(res.funnel);
    renderTable();
    status(res.rows.length + ' designs built');
    state.busy = false;
    $('btn-run').disabled = false;
  }

  function onRunProgress(p) {
    status(p.phase + ' ' + fmtInt(p.done) + ' / ' + fmtInt(p.total) +
      (p.built !== undefined ? ' — ' + fmtInt(p.built) + ' built' : ''));
  }

  /* The funnel, in the same shape the README reports it: what each stage
   * removed, not just what survived. */
  function renderFunnel(f) {
    const box = $('funnel-readout');
    box.textContent = '';
    const stages = [
      ['pairs asked for', f.raw, f.linkers + ' linkers \u00d7 ' + f.e3s + ' E3 ligands'],
      ['attachment chemistry', f.attachment, 'the bond about to be formed must be one a chemist would make'],
      ['assembled and scored', f.assembled, f.truncated ? 'capped — raise the limit to build more' : 'every one built in the browser'],
    ];
    for (const [label, n, note] of stages) {
      const s = el('div', 'funnel-stage');
      s.appendChild(el('div', 'fs-n', fmtInt(n)));
      s.appendChild(el('div', 'fs-l', label));
      s.appendChild(el('div', 'fs-note', note));
      box.appendChild(s);
    }
    if (f.refused_unrepairable) {
      const s = el('div', 'funnel-stage dim');
      s.appendChild(el('div', 'fs-n', fmtInt(f.refused_unrepairable)));
      s.appendChild(el('div', 'fs-l', 'refused, no clean repair'));
      s.appendChild(el('div', 'fs-note', 'the offending atom could not be mutated without breaking the piece'));
      box.appendChild(s);
    }
  }

  const COLUMNS = [
    { key: 'rank', label: '#', get: (r, i) => i + 1, sortable: false },
    { key: 'linker', label: 'linker', get: r => r.linkerName || r.linkerClass, sortable: true,
      sortVal: r => r.linkerClass || '' },
    { key: 'span', label: 'span', get: r => (r.linkerSpan === null ? '—' : r.linkerSpan), sortable: true,
      sortVal: r => r.linkerSpan === null ? -1 : r.linkerSpan },
    { key: 'e3', label: 'E3', get: r => r.e3Name || r.e3Family, sortable: true, sortVal: r => r.e3Family || '' },
    { key: 'mw', label: 'MW', get: r => r.properties.mw, sortable: true, sortVal: r => r.properties.mw },
    { key: 'clogp', label: 'cLogP', get: r => r.properties.clogp, sortable: true, sortVal: r => r.properties.clogp },
    { key: 'tpsa', label: 'TPSA', get: r => r.properties.tpsa, sortable: true, sortVal: r => r.properties.tpsa },
    { key: 'rotb', label: 'rot', get: r => r.properties.rotb, sortable: true, sortVal: r => r.properties.rotb },
    { key: 'developability', label: 'dev', get: r => r.developability.toFixed(3), sortable: true,
      sortVal: r => r.developability },
    { key: 'pair', label: 'this pairing', get: r => {
        if (!r.pair) return '\u2014';
        if (!r.pair.seen) return 'new pairing';
        const bits = [fmtInt(r.pair.seen) + ' made'];
        if (r.pair.high || r.pair.low) bits.push(r.pair.high + ' worked / ' + r.pair.low + ' did not');
        if (r.pairOnTarget) bits.push(r.pairOnTarget + ' on ' + state.target);
        return bits.join(' \u00b7 ');
      }, sortable: true, sortVal: r => (r.pair ? r.pair.seen : -1) },
    { key: 'model', label: 'model', get: r => (r.score === null || r.score === undefined)
        ? '\u2014' : r.score.toFixed(2), sortable: true,
      sortVal: r => (r.score === null || r.score === undefined ? -1 : r.score) },
    { key: 'uses', label: 'piece uses', get: r => fmtInt(r.linkerUses) + ' / ' + fmtInt(r.e3Uses),
      sortable: true, sortVal: r => r.linkerUses },
    { key: 'joins', label: 'bonds to make', get: r => r.synthesis
        ? r.synthesis.warheadJoin.name + ' + ' + r.synthesis.e3Join.name : '', sortable: false },
    { key: 'notes', label: 'notes', get: r => {
        const bits = [];
        if (r.alerts && r.alerts.length) bits.push(r.alerts.join(', '));
        if (r.repairNote) bits.push('repaired: ' + r.repairNote);
        return bits.join(' · ');
      }, sortable: false },
  ];

  function sortedRows() {
    const col = COLUMNS.find(c => c.key === state.sort.key);
    if (!col || !col.sortVal) return state.rows;
    const dir = state.sort.dir;
    return state.rows.slice().sort((a, b) => {
      const x = col.sortVal(a), y = col.sortVal(b);
      if (x === y) return 0;
      return (x > y ? 1 : -1) * dir;
    });
  }

  function renderTable() {
    const box = $('results-body');
    box.textContent = '';
    if (!state.rows.length) {
      box.appendChild(el('p', 'note', 'Nothing survived those filters. Widen the span, drop the ' +
        'minimum usage, or allow one-atom repairs.'));
      return;
    }
    const table = el('table', 'designs');
    const thead = el('thead');
    const hr = el('tr');
    for (const c of COLUMNS) {
      const th = el('th', c.sortable ? 'sortable' : null, c.label);
      if (c.sortable) {
        if (state.sort.key === c.key) th.classList.add(state.sort.dir === -1 ? 'desc' : 'asc');
        th.addEventListener('click', () => {
          if (state.sort.key === c.key) state.sort.dir *= -1;
          else state.sort = { key: c.key, dir: -1 };
          renderTable();
        });
      }
      hr.appendChild(th);
    }
    thead.appendChild(hr);
    table.appendChild(thead);

    const tbody = el('tbody');
    sortedRows().forEach((r, i) => {
      const tr = el('tr');
      if (r.alerts && r.alerts.length) tr.classList.add('has-alert');
      if (r.repairNote) tr.classList.add('repaired');
      COLUMNS.forEach(c => tr.appendChild(el('td', 'col-' + c.key, String(c.get(r, i)))));
      tr.addEventListener('click', () => showDetail(r));
      tbody.appendChild(tr);
    });
    table.appendChild(tbody);
    box.appendChild(table);
  }

  async function showDetail(row) {
    const box = $('detail');
    box.hidden = false;
    box.textContent = '';
    box.appendChild(el('div', 'detail-head', 'Design detail'));
    const drawing = el('div', 'drawing');
    drawing.appendChild(el('div', 'empty', 'drawing…'));
    box.appendChild(drawing);

    const props = el('div', 'inline-props');
    const p = row.properties;
    [['MW', p.mw], ['cLogP', p.clogp], ['TPSA', p.tpsa], ['HBD', p.hbd], ['HBA', p.hba],
     ['rot. bonds', p.rotb], ['rings', p.rings], ['heavy atoms', p.heavy]]
      .forEach(([k, v]) => props.appendChild(el('span', null, k + ' ' + v)));
    props.appendChild(el('span', 'dev', 'developability ' + row.developability));
    box.appendChild(props);

    for (const f of row.flags || []) box.appendChild(el('div', 'flag', f));
    for (const a of row.alerts || []) box.appendChild(el('div', 'flag alert', 'alert created by the join: ' + a));
    if (row.repairNote) {
      box.appendChild(el('div', 'flag repaired',
        'this pairing was refused — ' + row.refused + ' — and repaired by mutating the linker: ' + row.repairNote));
    }
    if (row.synthesis) box.appendChild(synthesisBlock(row.synthesis));
    box.appendChild(precedentBlock(row));

    const smi = el('code', 'full-smiles', row.smiles);
    box.appendChild(smi);
    const copy = el('button', null, 'Copy SMILES');
    copy.type = 'button';
    copy.addEventListener('click', () => {
      navigator.clipboard.writeText(row.smiles).then(() => { copy.textContent = 'Copied'; });
    });
    box.appendChild(copy);
    box.scrollIntoView({ behavior: 'smooth', block: 'nearest' });

    const res = await ask('draw', {
      smiles: row.smiles, pieces: [row.warhead, row.linker, row.e3],
      width: Math.min(900, box.clientWidth || 760), height: 300,
    });
    drawing.innerHTML = res.svg || '<div class="empty">could not draw this one</div>';
  }


  /* What the corpus has actually done with these pieces, and what the model
   * score is worth for this chemist's target. */
  function precedentBlock(row) {
    const wrap = el('div', 'synthesis');
    wrap.appendChild(el('div', 'synthesis-head', 'What has been made with these pieces'));

    const pair = row.pair;
    const line = el('div', 'synthesis-note');
    if (!pair || !pair.seen) {
      line.textContent = 'This linker and this E3 ligand have not been put together in the ' +
        'corpus. That is not an argument against it \u2014 most pairings have never been made.';
    } else {
      let text = 'This exact pairing appears in ' + fmtInt(pair.seen) + ' degrader' +
        (pair.seen === 1 ? '' : 's');
      if (pair.high || pair.low) {
        text += ', of which ' + pair.high + ' degraded well and ' + pair.low + ' did not';
      }
      if ((pair.targets || []).length) {
        text += '. Targets: ' + pair.targets.map(t => t[0] + ' (' + t[1] + ')').join(', ');
      }
      line.textContent = text + '.';
    }
    wrap.appendChild(line);

    if (pair && pair.stereoInsensitive) {
      wrap.appendChild(el('div', 'synthesis-note',
        'Matched ignoring stereochemistry: the shelf was cut out of 3D structures, which ' +
        'always carry a configuration, while the corpus leaves the glutarimide centre ' +
        'unspecified \u2014 as the papers mostly do, since it racemises.'));
    }

    if (row.linkerRecord && (row.linkerRecord.targets || []).length) {
      wrap.appendChild(el('div', 'synthesis-note',
        'This linker has been used against: ' +
        row.linkerRecord.targets.map(t => t[0] + ' (' + t[1] + ')').join(', ') + '.'));
    }

    if (row.score !== null && row.score !== undefined && state.model) {
      const known = state.target && state.model.targets.indexOf(state.target) !== -1;
      const a = state.model.auroc;
      const n = el('div', 'synthesis-note');
      n.textContent = 'Model score ' + row.score.toFixed(2) + '. ' + (known
        ? 'Your target is one the corpus has labelled data for, where this model reaches ' +
          'AUROC around 0.7\u20130.8 within the target.'
        : 'On targets held out of training it reaches AUROC ' + a.target.mean.toFixed(2) +
          ' \u00b1 ' + a.target.sd.toFixed(2) + ' \u2014 treat it as a tiebreaker, not a ranking.');
      wrap.appendChild(n);
    }
    return wrap;
  }

  // -------------------------------------------------------------- exports
  function download(name, text, mime) {
    const blob = new Blob([text], { type: mime });
    const url = URL.createObjectURL(blob);
    const a = document.createElement('a');
    a.href = url; a.download = name;
    document.body.appendChild(a); a.click(); a.remove();
    setTimeout(() => URL.revokeObjectURL(url), 1000);
  }

  function exportCSV() {
    if (!state.rows.length) return;
    download('las-protacs-designs.csv', toCSV(sortedRows()), 'text/csv');
  }
  function exportSMI() {
    if (!state.rows.length) return;
    download('las-protacs-designs.smi', sortedRows().map((r, i) => r.smiles + '\tdesign_' + (i + 1)).join('\n'),
      'chemical/x-daylight-smiles');
  }

  /* Kept in the UI thread so the export matches what is on screen, including
   * the sort the chemist chose. */
  function toCSV(rows) {
    const head = ['design', 'smiles', 'mw', 'clogp', 'tpsa', 'hbd', 'hba', 'rotb', 'rings', 'heavy',
      'developability', 'alerts', 'flags', 'warhead_join', 'warhead_join_how', 'e3_join', 'e3_join_how',
      'linker', 'linker_class', 'linker_span', 'linker_uses', 'e3', 'e3_family', 'e3_uses',
      'pairing_made', 'pairing_worked', 'pairing_failed', 'pairing_targets', 'model_score',
      'repaired_from', 'repair', 'warhead'];
    const esc = v => {
      const s = v === null || v === undefined ? '' : String(v);
      return /[",\n]/.test(s) ? '"' + s.replace(/"/g, '""') + '"' : s;
    };
    const lines = [head.join(',')];
    rows.forEach((r, i) => {
      const p = r.properties;
      lines.push([
        'design_' + (i + 1), r.smiles, p.mw, p.clogp, p.tpsa, p.hbd, p.hba, p.rotb, p.rings, p.heavy,
        r.developability, (r.alerts || []).join('; '), (r.flags || []).join('; '),
        r.synthesis ? r.synthesis.warheadJoin.name : '', r.synthesis ? r.synthesis.warheadJoin.how : '',
        r.synthesis ? r.synthesis.e3Join.name : '', r.synthesis ? r.synthesis.e3Join.how : '',
        r.linker, r.linkerClass, r.linkerSpan, r.linkerUses, r.e3, r.e3Family, r.e3Uses,
        r.pair ? r.pair.seen : '', r.pair ? (r.pair.high || 0) : '', r.pair ? (r.pair.low || 0) : '',
        r.pair ? (r.pair.targets || []).map(t => t[0]).join('; ') : '',
        (r.score === null || r.score === undefined) ? '' : r.score.toFixed(4),
        r.repairedFrom || '', r.repairNote || '', r.warhead,
      ].map(esc).join(','));
    });
    return lines.join('\n');
  }

  // ----------------------------------------------------------------- boot
  function bind() {
    document.querySelectorAll('.mode-option').forEach(n =>
      n.addEventListener('click', () => setMode(n.dataset.mode)));
    $('btn-analyse').addEventListener('click', () => analyse().catch(e => status(e.message, true)));
    $('btn-run').addEventListener('click', () => run().catch(e => status(e.message, true)));
    $('span-min').addEventListener('input', syncSpan);
    $('span-max').addEventListener('input', syncSpan);
    $('btn-csv').addEventListener('click', exportCSV);
    $('btn-smi').addEventListener('click', exportSMI);
    $('select-all-types').addEventListener('click', () => {
      document.querySelectorAll('#chemotypes input').forEach(c => { c.checked = true; });
    });
    $('clear-types').addEventListener('click', () => {
      document.querySelectorAll('#chemotypes input').forEach(c => { c.checked = false; });
    });
    renderExamples();
    setMode('lead');
  }

  bind();
  status('starting the chemistry engine…');
  ask('init').then(ready => {
    renderFilters(ready);
    status('');
    $('bench').classList.remove('loading');
  }).catch(e => status('could not start: ' + e.message, true));
})();
