/* Anchored decomposition in the browser: port of src/lasprotacs/decompose.py.
 *
 * Same algorithm, three different primitives, because MinimalLib has no
 * RWMol and no FragmentOnBonds:
 *
 *   rings       RDKit's symmetrised SSSR is not exposed to JavaScript, so
 *               ring perception is rebuilt here: ring bonds come from the
 *               SMARTS *@*, and the smallest cycle through each ring bond is
 *               found by breadth-first search inside the ring-bond subgraph.
 *               Ring systems then merge the way decompose.py merges them --
 *               sharing a bond, not an atom, so spiro linkers stay spacers.
 *
 *   cutting     Fragments are cut in molblock text: atom and bond lines are
 *               filtered to the fragment, and each severed bond gets an R
 *               atom carrying the map number, placed at the coordinates of
 *               the atom it replaces.  Coordinates are generated first, so
 *               wedges carry the stereochemistry through the round trip --
 *               a glutarimide or a hydroxyproline that lost its configuration
 *               here would be a different ligand.
 *
 *   choice      decompose.py walks outwards and stops at the first scaffold
 *               ring; the same stop condition is expressed here as a test on
 *               the cut itself -- the atom on the warhead side of the
 *               warhead-linker bond has to be a scaffold atom.
 */
const LASDecompose = (function () {
  let RD = null;
  function setRDKit(k) { RD = k; LASChemRef = (typeof LASChem !== 'undefined') ? LASChem : require('./chem.js'); }
  let LASChemRef = null;

  const MIN_WARHEAD_HEAVY = 6;
  const MAX_SPACER_SUBSTITUENTS = 2;

  /* Two patterns per family: a small specific core that answers "which
   * ligase is this?", and the whole ligand as a chemist would draw it, which
   * is what anchors the cut.  Copied from e3_library.py. */
  const E3_FAMILIES = [
    {
      name: 'CRBN', anchor: 'phthalimide-glutarimide',
      core: 'O=C1CCCC(=O)[NX3H1]1',
      ligand: 'O=C1CCC(N2C(=O)c3ccccc3C2=O)C(=O)[NX3H1]1',
      note: 'IMiD class, phthalimide variant',
    },
    {
      name: 'CRBN', anchor: 'isoindolinone-glutarimide',
      core: 'O=C1CCCC(=O)[NX3H1]1',
      ligand: 'O=C1CCC(N2Cc3ccccc3C2=O)C(=O)[NX3H1]1',
      note: 'IMiD class, isoindolinone variant',
    },
    {
      name: 'VHL', anchor: 'VH032',
      core: '[OX2H1][CH1]1C[CH1](C(=O)[NX3])N([CX3]=O)C1',
      ligand: 'Cc1ncsc1-c1ccc(CNC(=O)C2CC(O)CN2C(=O)C([NX3])C(C)(C)C)cc1',
      note: 'VH032 / VHL-ligand class',
    },
    {
      name: 'VHL', anchor: 'hydroxyproline-generic',
      core: '[OX2H1][CH1]1C[CH1](C(=O)[NX3])N([CX3]=O)C1',
      ligand: '[OX2H1]C1CC(C(=O)[NX3])N(C(=O)C([NX3])C(C)(C)C)C1',
      note: 'VHL ligand without the methylthiazole recognised',
    },
    {
      name: 'IAP', anchor: 'AVPI-mimetic',
      core: '[CH3][NX3H1][CH1]([CH3])C(=O)[NX3H1][CH1]([CH1]([CH3])[CH3])C(=O)',
      ligand: '[CH3][NX3H1][CH1]([CH3])C(=O)N1[CH1](CCC1)C(=O)[NX3]',
      note: 'SMAC-mimetic class',
    },
    {
      name: 'MDM2', anchor: 'nutlin',
      core: 'Clc1ccc(cc1)C1=N[CH1]([CH1](N1)c1ccc(Cl)cc1)',
      ligand: 'Clc1ccc(cc1)C1=N[CH1]([CH1](N1)c1ccc(Cl)cc1)',
      note: 'nutlin / idasanutlin class',
    },
  ];

  function matches(mol, smarts) {
    try {
      return JSON.parse(mol.get_substruct_matches(LASChemRef.qmol(smarts)) || '[]');
    } catch (e) { return []; }
  }

  function identifyE3(mol) {
    let fallback = null;
    for (const fam of E3_FAMILIES) {
      if (!matches(mol, fam.core).length) continue;
      if (matches(mol, fam.ligand).length) return fam;
      if (!fallback) fallback = fam;
    }
    return fallback;
  }

  // ------------------------------------------------------------- the graph
  function graphOf(mol) {
    const j = JSON.parse(mol.get_json()).molecules[0];
    const atoms = (j.atoms || []).map(a => ({ z: a.z === undefined ? 6 : a.z }));
    const bonds = (j.bonds || []).map(b => ({ a: b.atoms[0], b: b.atoms[1] }));
    const nbr = atoms.map(() => []);
    bonds.forEach((b, i) => { nbr[b.a].push({ atom: b.b, bond: i }); nbr[b.b].push({ atom: b.a, bond: i }); });

    const aromatic = new Set();
    for (const m of matches(mol, '[a]')) aromatic.add(m.atoms[0]);
    const ringBonds = new Set();
    for (const m of matches(mol, '*@*')) (m.bonds || []).forEach(i => ringBonds.add(i));

    return { atoms, bonds, nbr, aromatic, ringBonds };
  }

  /* Smallest cycle through every ring bond.  Removing the bond and finding
   * the shortest path back between its ends gives the smallest ring it
   * belongs to; the set of those over all ring bonds covers every ring the
   * scaffold test cares about. */
  function smallestRings(g) {
    const seen = new Set();
    const rings = [];
    for (const bi of g.ringBonds) {
      const { a, b } = g.bonds[bi];
      const prev = new Map([[a, -1]]);
      const queue = [a];
      let found = false;
      while (queue.length && !found) {
        const cur = queue.shift();
        for (const e of g.nbr[cur]) {
          if (e.bond === bi) continue;
          if (!g.ringBonds.has(e.bond)) continue;
          if (prev.has(e.atom)) continue;
          prev.set(e.atom, cur);
          if (e.atom === b) { found = true; break; }
          queue.push(e.atom);
        }
      }
      if (!found) continue;
      const ring = [];
      for (let cur = b; cur !== -1; cur = prev.get(cur)) ring.push(cur);
      const key = ring.slice().sort((x, y) => x - y).join(',');
      if (seen.has(key)) continue;
      seen.add(key);
      rings.push(new Set(ring));
    }
    return rings;
  }

  function intersectionSize(a, b) {
    let n = 0;
    for (const x of a) if (b.has(x)) n++;
    return n;
  }

  /* A scaffold is a ring system that is aromatic, fused, or decorated with
   * more than two exocyclic bonds.  Everything else is a spacer ring the walk
   * passes straight through. */
  function scaffoldAtoms(g) {
    const rings = smallestRings(g);
    const systems = [];
    for (const r of rings) {
      let merged = new Set(r);
      for (let i = systems.length - 1; i >= 0; i--) {
        if (intersectionSize(systems[i], r) >= 2) {
          for (const x of systems[i]) merged.add(x);
          systems.splice(i, 1);
        }
      }
      systems.push(merged);
    }

    const out = new Set();
    for (const s of systems) {
      let aromatic = false;
      for (const i of s) if (g.aromatic.has(i)) { aromatic = true; break; }
      if (aromatic) { for (const i of s) out.add(i); continue; }

      let inside = 0;
      for (const r of rings) {
        let all = true;
        for (const x of r) if (!s.has(x)) { all = false; break; }
        if (all) inside++;
      }
      if (inside >= 2) { for (const i of s) out.add(i); continue; }

      let exocyclic = 0;
      for (const i of s) {
        for (const e of g.nbr[i]) {
          if (!s.has(e.atom) && g.atoms[e.atom].z > 1) exocyclic++;
        }
      }
      if (exocyclic > MAX_SPACER_SUBSTITUENTS) { for (const i of s) out.add(i); }
    }
    return out;
  }

  function exitBonds(g, atomSet) {
    const out = [];
    g.bonds.forEach((b, i) => {
      const insideA = atomSet.has(b.a), insideB = atomSet.has(b.b);
      if (insideA && !insideB) out.push({ bond: i, inside: b.a, outside: b.b });
      else if (insideB && !insideA) out.push({ bond: i, inside: b.b, outside: b.a });
    });
    return out;
  }

  function walkLinker(g, start, blocked, scaffold) {
    const seen = new Set();
    const queue = [start];
    while (queue.length) {
      const idx = queue.shift();
      if (seen.has(idx) || blocked.has(idx) || scaffold.has(idx)) continue;
      seen.add(idx);
      for (const e of g.nbr[idx]) {
        if (!seen.has(e.atom) && !blocked.has(e.atom) && !scaffold.has(e.atom)) queue.push(e.atom);
      }
    }
    return seen;
  }


  /* The connected component holding `start` once `cutBonds` are removed. */
  function component(g, start, cutBonds) {
    const seen = new Set();
    const queue = [start];
    while (queue.length) {
      const idx = queue.shift();
      if (seen.has(idx)) continue;
      seen.add(idx);
      for (const e of g.nbr[idx]) {
        if (!cutBonds.has(e.bond) && !seen.has(e.atom)) queue.push(e.atom);
      }
    }
    return seen;
  }

  // ---------------------------------------------------------- molblock cuts
  function parseMolblock(text) {
    const lines = text.split('\n');
    const counts = lines[3];
    const nAtoms = parseInt(counts.slice(0, 3), 10);
    const nBonds = parseInt(counts.slice(3, 6), 10);
    const atomLines = lines.slice(4, 4 + nAtoms);
    const bondLines = lines.slice(4 + nAtoms, 4 + nAtoms + nBonds);
    const bonds = bondLines.map(l => ({
      a: parseInt(l.slice(0, 3), 10) - 1,
      b: parseInt(l.slice(3, 6), 10) - 1,
      rest: l.slice(6),
    }));

    /* Charges, isotopes and radicals live in M lines after the bond block,
     * not in the atom lines.  Dropping them silently turns a nitro group into
     * a pentavalent nitrogen, and the fragment then fails to sanitise -- which
     * reads as "this degrader does not decompose" rather than as a bug. */
    const props = { CHG: [], ISO: [], RAD: [] };
    for (const line of lines.slice(4 + nAtoms + nBonds)) {
      const kind = line.slice(3, 6);
      if (!(kind in props)) continue;
      const count = parseInt(line.slice(6, 9), 10);
      for (let k = 0; k < count; k++) {
        const at = parseInt(line.slice(9 + k * 8, 13 + k * 8), 10) - 1;
        const val = parseInt(line.slice(13 + k * 8, 17 + k * 8), 10);
        props[kind].push([at, val]);
      }
    }
    return { atomLines, bonds, props };
  }

  function propertyLines(props, idx) {
    const out = [];
    for (const kind of Object.keys(props)) {
      const kept = props[kind].filter(([at]) => idx.has(at)).map(([at, v]) => [idx.get(at), v]);
      for (let i = 0; i < kept.length; i += 8) {
        const chunk = kept.slice(i, i + 8);
        let line = 'M  ' + kind + String(chunk.length).padStart(3, ' ');
        for (const [at, v] of chunk) {
          line += String(at).padStart(4, ' ') + String(v).padStart(4, ' ');
        }
        out.push(line);
      }
    }
    return out;
  }

  function atomLineWithLabel(coordSource, label) {
    // Columns: x, y, z then the symbol; the atom-atom mapping field carries
    // the label, which RDKit reads back as an atom map number.
    const xyz = coordSource.slice(0, 30);
    return xyz + ' R   0  0  0  0  0  0  0  0  0' + String(label).padStart(3, ' ') + '  0  0';
  }

  /* Write the sub-molecule spanned by `keep`, with an R atom standing in for
   * every severed bond.
   *
   * The severed bond keeps its original wedge and its original direction,
   * with the R atom sitting at the coordinates of the atom it replaces.  That
   * is not a detail: on JQ1 the bond to the linker is the wedge that defines
   * the stereocentre, so writing a plain bond here hands back a warhead whose
   * configuration has quietly gone missing. */
  function fragmentSmiles(mb, keep, cuts) {
    const idx = new Map();
    const atomOut = [];
    for (const i of keep) { idx.set(i, atomOut.length + 1); atomOut.push(mb.atomLines[i]); }

    const bondOut = [];
    mb.bonds.forEach(b => {
      if (keep.has(b.a) && keep.has(b.b)) {
        bondOut.push(String(idx.get(b.a)).padStart(3, ' ') + String(idx.get(b.b)).padStart(3, ' ') + b.rest);
      }
    });
    for (const cut of cuts) {
      if (!keep.has(cut.inside)) continue;
      atomOut.push(atomLineWithLabel(mb.atomLines[cut.outside], cut.label));
      const rIdx = atomOut.length;
      const orig = cut.bond === undefined ? null : mb.bonds[cut.bond];
      const rest = orig ? orig.rest : '  1  0';
      const firstIsKept = !orig || orig.a === cut.inside;
      const pair = firstIsKept
        ? [idx.get(cut.inside), rIdx]
        : [rIdx, idx.get(cut.inside)];
      bondOut.push(String(pair[0]).padStart(3, ' ') + String(pair[1]).padStart(3, ' ') + rest);
    }

    const counts = String(atomOut.length).padStart(3, ' ') + String(bondOut.length).padStart(3, ' ') +
      '  0  0  0  0  0  0  0  0999 V2000';
    const text = ['', '     RDKit          2D', '', counts]
      .concat(atomOut, bondOut, propertyLines(mb.props, idx), ['M  END']).join('\n');

    let m = null;
    try { m = RD.get_mol(text); } catch (e) { return null; }
    if (!m) return null;
    try {
      if (!m.is_valid()) return null;
      return m.get_smiles().replace(/\[(\d)\*\]/g, (_, d) => '[*:' + d + ']');
    } catch (e) {
      return null;
    } finally { m.delete(); }
  }

  function heavyCount(g, atoms) {
    let n = 0;
    for (const i of atoms) if (g.atoms[i].z > 1) n++;
    return n;
  }

  // ------------------------------------------------------------- decompose
  function decompose(smiles) {
    if (!LASChemRef) LASChemRef = (typeof LASChem !== 'undefined') ? LASChem : null;
    let mol = null;
    try { mol = RD.get_mol(smiles); } catch (e) { return null; }
    if (!mol) return null;
    try {
      if (!mol.is_valid()) return null;
      const fam = identifyE3(mol);
      if (!fam) return null;
      const ligandMatches = matches(mol, fam.ligand);
      if (!ligandMatches.length) return null;

      const g = graphOf(mol);
      const scaffold = scaffoldAtoms(g);
      mol.set_new_coords();
      const mb = parseMolblock(mol.get_molblock());

      let best = null;
      for (const lm of ligandMatches) {
        const e3Atoms = new Set(lm.atoms);
        for (const exit of exitBonds(g, e3Atoms)) {
          const linkerAtoms = walkLinker(g, exit.outside, e3Atoms, scaffold);
          if (!linkerAtoms.size) continue;

          // Only bonds leaving the *linker* count.  A cap on the E3 ligand
          // leaves the ligand, not the linker, and counting those made every
          // capped VHL degrader look branched.
          const leaving = exitBonds(g, linkerAtoms).filter(e => !e3Atoms.has(e.outside));
          if (leaving.length !== 1) continue;
          const wh = leaving[0];
          if (wh.bond === exit.bond) continue;
          // The walk stops at the first scaffold ring, so the warhead side of
          // this bond must be a scaffold atom.
          if (!scaffold.has(wh.outside)) continue;

          // The pieces are the connected components left once the two bonds
          // are cut -- not "everything that is not the ligand".  An acyl cap
          // on a VHL tert-leucine hangs off the ligand and travels with it.
          const cutSet = new Set([wh.bond, exit.bond]);
          const warheadAtoms = component(g, wh.outside, cutSet);
          const e3Comp = component(g, exit.inside, cutSet);
          if (heavyCount(g, warheadAtoms) < MIN_WARHEAD_HEAVY) continue;

          const cuts = [
            { inside: wh.outside, outside: wh.inside, label: 1, bond: wh.bond },     // warhead side
            { inside: wh.inside, outside: wh.outside, label: 1, bond: wh.bond },     // linker, warhead end
            { inside: exit.outside, outside: exit.inside, label: 2, bond: exit.bond },// linker, E3 end
            { inside: exit.inside, outside: exit.outside, label: 2, bond: exit.bond },// E3 side
          ];
          const warhead = fragmentSmiles(mb, warheadAtoms, [cuts[0]]);
          const linker = fragmentSmiles(mb, linkerAtoms, [cuts[1], cuts[2]]);
          const e3 = fragmentSmiles(mb, e3Comp, [cuts[3]]);
          if (!warhead || !linker || !e3) continue;

          const key = heavyCount(g, warheadAtoms);
          if (!best || key > best.key) {
            best = {
              key,
              value: {
                warhead, linker, e3,
                e3_family: fam.name,
                e3_anchor: fam.anchor,
                linker_heavy: heavyCount(g, linkerAtoms),
              },
            };
          }
        }
      }
      return best ? best.value : null;
    } catch (e) {
      return null;
    } finally {
      mol.delete();
    }
  }

  return { setRDKit, decompose, identifyE3, scaffoldAtoms, graphOf, smallestRings, E3_FAMILIES };
})();

if (typeof module !== 'undefined' && module.exports) module.exports = LASDecompose;
