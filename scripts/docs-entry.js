// Docs bundle entry: the library plus the pieces of Core and algebraic the pages use directly.
export * from "../index.js";
export { Rational, Integer } from "@ratmath/core";
export { realRoots, format as formatAlgebraic, cosMinimal } from "@ratmath/algebraic";
