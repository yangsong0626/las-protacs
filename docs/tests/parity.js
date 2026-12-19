/* Replay the Python library's answers through the JavaScript port.
 *
 * docs/tests/reference.json is written by scripts/make_reference.py from the
 * Python library.  Every case here is the same three pieces going through the
 * browser code, and every field is compared: whether the join is allowed, the
 * wording of a refusal, the repaired linker, the assembled SMILES, the
 * properties, the developability score, the flags, the new alerts, and the
 * decomposition.  A disagreement is a failing row, not a footnote.
 *
 * Runs in the browser (parity.html) and in node (node parity.js).
 */
(function (root) {
  function sameList(a, b) {
    a = a || []; b = b || [];
    return a.length === b.length && a.every((x, i) => x === b[i]);
  }

  function close(a, b, tol) {
    if (a === undefined || b === undefined) return a === b;
    return Math.abs(a - b) <= tol;
  }

  /* Flag wording must match exactly; a number inside it may differ by one. */
  function sameFlags(a, b) {
    a = a || []; b = b || [];
    if (a.length !== b.length) return false;
    return a.every((x, i) => {
      const y = b[i];
      if (x === y) return true;
      const shape = s => s.replace(/-?\d+(\.\d+)?/g, '#');
      if (shape(x) !== shape(y)) return false;
      const nx = x.match(/-?\d+(\.\d+)?/g) || [];
      const ny = y.match(/-?\d+(\.\d+)?/g) || [];
      return nx.every((v, k) => Math.abs(Number(v) - Number(ny[k])) <= 1);
    });
  }

  /* Stand-in for assemble.same_molecule(): same constitution, same multiset
   * of CIP labels.  Canonical-SMILES equality is nearly this test, but it
   * reports the cyclohexane @/@@ convention as a difference, and that
   * convention is exactly what differs between molzip and the string splice. */
  function makeSameMolecule(RD) {
    const flatten = s => {
      let m = null;
      try { m = RD.get_mol(s); } catch (e) { return null; }
      if (!m || !m.is_valid()) { m && m.delete(); return null; }
      let tags = '';
      try { tags = m.get_stereo_tags(); } catch (e) { tags = ''; }
      const smi = m.get_smiles();
      m.delete();
      const bare = smi.replace(/@/g, '').replace(/[/\\]/g, '');
      let f = null;
      try { f = RD.get_mol(bare); } catch (e) { return null; }
      const flat = (f && f.is_valid()) ? f.get_smiles() : bare;
      f && f.delete();
      const codes = (tags.match(/"[RS]"/g) || []).sort().join(',');
      return flat + ' | ' + codes;
    };
    return (a, b) => {
      if (a === b) return true;
      const fa = flatten(a), fb = flatten(b);
      return fa !== null && fa === fb;
    };
  }

  function runParity(ref, Chem, Decomp, sameMolecule, Design) {
    const failures = [];
    const counts = { cases: 0, decompositions: 0, checks: 0 };

    function check(ok, label, detail) {
      counts.checks++;
      if (!ok) failures.push({ label, detail });
    }

    for (const c of ref.cases) {
      counts.cases++;
      const where = c.warhead + ' | ' + c.linker + ' | ' + c.e3;

      const ok = Chem.attachmentOk(c.warhead, c.linker, c.e3);
      check(ok === c.attachment_ok, 'attachment_ok', where +
        ' -> js ' + ok + ', python ' + c.attachment_ok);

      const reason = Chem.attachmentReason(c.warhead, c.linker, c.e3);
      check(reason === c.attachment_reason, 'attachment_reason', where +
        '\n  js     ' + reason + '\n  python ' + c.attachment_reason);

      if (c.attachment_ok) {
        const smi = Chem.assemble(c.warhead, c.linker, c.e3);
        // The cyclohexane @/@@ convention differs between molzip and the
        // string splice; assemble.py's same_molecule() is the arbiter.
        const agrees = smi === c.smiles || (smi && c.smiles && sameMolecule(smi, c.smiles));
        check(agrees, 'assemble', where + '\n  js     ' + smi + '\n  python ' + c.smiles);

        if (smi && c.properties) {
          const p = Chem.properties(smi);
          check(!!p, 'properties present', where);
          if (p) {
            const q = c.properties;
            check(close(p.mw, q.mw, 0.15), 'properties.mw', where + ' js ' + p.mw + ' python ' + q.mw);
            check(close(p.clogp, q.clogp, 0.02), 'properties.clogp', where + ' js ' + p.clogp + ' python ' + q.clogp);
            check(close(p.tpsa, q.tpsa, 0.15), 'properties.tpsa', where + ' js ' + p.tpsa + ' python ' + q.tpsa);
            check(p.hbd === q.hbd, 'properties.hbd', where + ' js ' + p.hbd + ' python ' + q.hbd);
            check(p.hba === q.hba, 'properties.hba', where + ' js ' + p.hba + ' python ' + q.hba);
            check(p.rotb === q.rotb, 'properties.rotb', where + ' js ' + p.rotb + ' python ' + q.rotb);
            check(p.rings === q.rings, 'properties.rings', where + ' js ' + p.rings + ' python ' + q.rings);
            check(p.heavy === q.heavy, 'properties.heavy', where + ' js ' + p.heavy + ' python ' + q.heavy);
            check(close(Chem.developability(p), c.developability, 0.004), 'developability',
              where + ' js ' + Chem.developability(p) + ' python ' + c.developability);
            // The vendored RDKit.js and the installed RDKit are different
            // builds, so TPSA can differ in the last decimal and carry the
            // rounded number in a flag with it.  Compare the wording exactly
            // and the numbers to within one unit.
            check(sameFlags(Chem.flags(p), c.flags), 'flags', where +
              '\n  js     ' + JSON.stringify(Chem.flags(p)) + '\n  python ' + JSON.stringify(c.flags));
          }
          if (c.synthesis) {
            const syn = Design.synthesis(c.warhead, c.linker, c.e3);
            check(!!syn, 'synthesis present', where);
            if (syn) {
              for (const side of ['warheadJoin', 'e3Join']) {
                const pyKey = side === 'warheadJoin' ? 'warhead_join' : 'e3_join';
                const got = syn[side], want = c.synthesis[pyKey];
                check(got.bond === want.bond, 'synthesis.' + side + '.bond',
                  where + ' js ' + got.bond + ' python ' + want.bond);
                check(got.name === want.name, 'synthesis.' + side + '.name',
                  where + '\n  js     ' + got.name + '\n  python ' + want.name);
                check(got.how === want.how, 'synthesis.' + side + '.how',
                  where + '\n  js     ' + got.how + '\n  python ' + want.how);
              }
              check(sameList(syn.notes, c.synthesis.notes), 'synthesis.notes', where);
            }
          }

          const alerts = Chem.newAlerts(smi, [c.warhead, c.linker, c.e3]);
          check(sameList(alerts, c.new_alerts), 'new_alerts', where +
            '\n  js     ' + JSON.stringify(alerts) + '\n  python ' + JSON.stringify(c.new_alerts));
        }
      } else {
        const fix = Chem.repairAttachment(c.warhead, c.linker, c.e3);
        if (c.repair === null) {
          check(fix === null, 'repair declined', where + ' js proposed ' + (fix && fix.linker));
        } else {
          check(!!fix, 'repair proposed', where + ' python proposed ' + c.repair.linker);
          if (fix) {
            const agrees = fix.linker === c.repair.linker ||
              sameMolecule(fix.linker.replace(/\[\*:\d\]/g, '[H]'), c.repair.linker.replace(/\[\*:\d\]/g, '[H]'));
            check(agrees, 'repair.linker', where +
              '\n  js     ' + fix.linker + '\n  python ' + c.repair.linker);
            check(fix.changed === c.repair.changed, 'repair.changed', where +
              '\n  js     ' + fix.changed + '\n  python ' + c.repair.changed);
          }
        }
      }
    }

    for (const d of ref.decompositions) {
      counts.decompositions++;
      const got = Decomp.decompose(d.smiles);
      const want = d.decomposition;
      if (want === null) {
        check(got === null, 'decompose declined', d.smiles + ' js returned ' + JSON.stringify(got));
        continue;
      }
      check(!!got, 'decompose returned', d.smiles);
      if (!got) continue;
      for (const field of ['warhead', 'linker', 'e3']) {
        const agrees = got[field] === want[field] ||
          sameMolecule(got[field].replace(/\[\*:\d\]/g, '[H]'), want[field].replace(/\[\*:\d\]/g, '[H]'));
        check(agrees, 'decompose.' + field,
          d.smiles + '\n  js     ' + got[field] + '\n  python ' + want[field]);
      }
      check(got.e3_family === want.e3_family, 'decompose.e3_family', d.smiles);
      check(got.e3_anchor === want.e3_anchor, 'decompose.e3_anchor',
        d.smiles + ' js ' + got.e3_anchor + ' python ' + want.e3_anchor);
      check(got.linker_heavy === want.linker_heavy, 'decompose.linker_heavy',
        d.smiles + ' js ' + got.linker_heavy + ' python ' + want.linker_heavy);
    }

    return { counts, failures };
  }

  root.runParity = runParity;
  root.makeSameMolecule = makeSameMolecule;
  if (typeof module !== 'undefined' && module.exports) module.exports = { runParity, makeSameMolecule };
})(typeof self !== 'undefined' ? self : globalThis);

/* --- node entry point ------------------------------------------------- */
if (typeof require !== 'undefined' && require.main === module) {
  const path = require('path');
  const fs = require('fs');
  const Chem = require('../js/chem.js');
  const Decomp = require('../js/decompose.js');
  const Design = require('../js/design.js');
  const initRDKit = require('../vendor/RDKit_minimal.js');
  const ref = JSON.parse(fs.readFileSync(path.join(__dirname, 'reference.json'), 'utf8'));

  initRDKit().then(RD => {
    Chem.setRDKit(RD);
    Decomp.setRDKit(RD);
    const sameMolecule = module.exports.makeSameMolecule(RD);
    const { counts, failures } = module.exports.runParity(ref, Chem, Decomp, sameMolecule, Design);
    console.log(`${counts.cases} cases, ${counts.decompositions} decompositions, ${counts.checks} field comparisons`);
    console.log(`failures: ${failures.length}`);
    const byLabel = {};
    for (const f of failures) byLabel[f.label] = (byLabel[f.label] || 0) + 1;
    for (const k of Object.keys(byLabel).sort()) console.log('  ' + k + ': ' + byLabel[k]);
    for (const f of failures.slice(0, 6)) console.log('\n[' + f.label + '] ' + f.detail);
    process.exitCode = failures.length ? 1 : 0;
  });
}
