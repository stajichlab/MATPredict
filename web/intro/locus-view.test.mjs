// node --test web/intro/locus-view.test.mjs
// The site map draws what the call counts, by the per-genome report's rules (plans/2026-12-31-review-followups.md, workstream A).
import test from "node:test";
import assert from "node:assert/strict";
import { hiddenNames, hideReason, locusSvg, markFormat2 } from "./locus-view.js";

const genes = () => [
  ["SLA2", 1000, 2500, "+", "flanking_conserved", "polished_agree"],
  ["MAT1-2-1", 3000, 3600, "+", "core_MAT", "polished_disagree", ["W", "MAT1-1-3", "first_pass_identity", "98.0% vs 30.1%"]],
  ["MAT1-1-3", 3100, 3200, "+", "core_MAT", "unpolished", ["L", "MAT1-2-1", "first_pass_identity", "98.0% vs 30.1%"]],
  ["MAT1-2-7", 4000, 4100, "+", "core_MAT", "unpolished"],
  ["MAT1-1-1", 6000, 6100, "+", "core_MAT", "unpolished", ["X", "", "not_counted", ""]],
  ["MAT1-1-2", 8000, 8100, "+", "core_MAT", "unpolished", ["L", "MAT1-2-1", "", ""]],      // lost, but 4 kb from its winner
];
const locus = (idiomorph = "MAT1-2", fmt2 = true) => { const l = ["c1", 1000, 9000, idiomorph, "medium", "mat_locus", genes()]; return fmt2 ? markFormat2(l) : l; };
const drawn = svg => [...svg.matchAll(/>([^<]+)<\/text>/g)].map(m => m[1]).filter(t => /^[A-Z]/.test(t));

test("format 2: overlapping L and X genes are not drawn, and are named with the reason", () => {
  const l = locus();
  assert.deepEqual(drawn(locusSvg(l)), ["SLA2", "MAT1-2-1", "MAT1-2-7", "MAT1-1-2"]);
  assert.deepEqual(hiddenNames(l), ["MAT1-1-3 (set aside for MAT1-2-1)", "MAT1-1-1 (not counted)"]);
});

test("an L gene that does not overlap its winner is drawn, with the reason in its tooltip", () => {
  assert.equal(hideReason(locus()[6][5], locus()), null);
  assert.match(locusSvg(locus()), /MAT1-1-2 [^<]*set aside for MAT1-2-1/);
});

test("an undetermined call hides no set-aside gene", () => {
  const l = locus("undetermined");
  assert.deepEqual(hiddenNames(l), ["MAT1-1-1 (not counted)"]);
});

test("a shard with no format (built before 2026-12-31) hides nothing", () => {
  const l = locus("MAT1-2", false);
  assert.deepEqual(hiddenNames(l), []);
  assert.equal(drawn(locusSvg(l)).length, 6);
});

test("only a search hit with no model is dashed; models that differ between tools are solid with a dark outline", () => {
  const polys = [...locusSvg(locus()).matchAll(/<polygon[^>]*>/g)].map(m => m[0]);
  assert.equal(polys.length, 4);
  assert.equal(polys.filter(p => p.includes("stroke-dasharray")).length, 2);    // MAT1-2-7, MAT1-1-2
  assert.equal(polys.filter(p => p.includes('stroke="var(--fg)"')).length, 1);  // MAT1-2-1
});
