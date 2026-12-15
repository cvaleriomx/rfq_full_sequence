# Local TRANSOPTR RFQSC element

[Design guide](../README.md) · [Fortran source](RFQSC.f) · [GPL license](LICENSE.txt)

This copy derives from TRANSOPTR `src/RFQ.f`, which credits Olivier Shelbaya,
TRIUMF. The original source hash is recorded in the Fortran header.

The September 9, 2026 adaptation renamed RFQ, RFQn and SCRFQ to RFQSC,
RFQSCn and SCRFQSC so the routines can coexist with the installed objects.
In SCRFQSC the QSC calculation uses CURRENT from COMMON/MOM/ in place of
the uninitialized local BNCHARGE. In mode 5 CURRENT carries the bunch charge
in coulombs, following the convention used in SC.f.

The designer includes this source in the generated `sy.f` only when
`transoptr.rfq_source_override` is set. The fixed-geometry current comparison
enables it for both runs and records its hash in `comparison.json`.
The external TRANSOPTR installation remains unchanged.

## Longitudinal gradient

The local element also includes the derivative of the two-term potential
coefficient A10 in F(6,5), following the ISAC RFQ comparison. In the source
variables the additive term is

```text
-CHARGE * VANEVOLT * omoc * (dA10/ds) * cspace * ccc / (2 * BETA**2 * Pold)
```

The derivative uses the same cubic spline as A10, with s in cm. Pold
accounts for the momentum normalization. Every explicit use of RFQSC,
including the fixed-geometry current comparison, includes this term.
The unified launcher selects this file with `transoptr.f65_gradient: true`.
See the [independent M55 check](../../docs/CW_MATCHING.md#longitudinal-check).
