// node --test web/intro/locus-view.test.mjs
// The site map draws what the call counts (plan docs/superpowers/plans/2026-12-31-review-followups.md, workstream A).
import test from "node:test";
import assert from "node:assert/strict";
import { counted, hiddenNames, locusSvg } from "./locus-view.js";

const locus = ["c1", 1000, 9000, "MAT1-2", "medium", "mat_locus", [
  ["SLA2", 1000, 2500, "+", "flanking_conserved", "polished_agree"],
  ["MAT1-2-1", 3000, 3600, "+", "core_MAT", "polished_disagree", ["W", "MAT1-1-3", "first_pass_identity", "98.0% vs 30.1%"]],
  ["MAT1-1-3", 3100, 3200, "+", "core_MAT", "unpolished", ["L", "MAT1-2-1", "first_pass_identity", "98.0% vs 30.1%"]],
  ["MAT1-2-7", 4000, 4100, "+", "core_MAT", "unpolished"],
  ["MAT1-1-1", 6000, 6100, "+", "core_MAT", "unpolished", ["X", "", "not_counted", ""]],
]];

test("set-aside and not-counted genes are not drawn, and are named", () => {
  assert.deepEqual(locus[6].filter(counted).map(g => g[0]), ["SLA2", "MAT1-2-1", "MAT1-2-7"]);
  assert.deepEqual(hiddenNames(locus), ["MAT1-1-3", "MAT1-1-1"]);
  const svg = locusSvg(locus);
  for (const name of ["SLA2", "MAT1-2-1", "MAT1-2-7"]) assert.match(svg, new RegExp(`>${name}</text>`));
  for (const name of ["MAT1-1-3", "MAT1-1-1"]) assert.doesNotMatch(svg, new RegExp(`>${name}`));
});

test("only a search hit with no model is dashed; models that differ between tools are solid", () => {
  const polys = [...locusSvg(locus).matchAll(/<polygon[^>]*>/g)].map(m => m[0]);
  assert.equal(polys.length, 3);
  assert.equal(polys.filter(p => p.includes("stroke-dasharray")).length, 1);   // MAT1-2-7
});
