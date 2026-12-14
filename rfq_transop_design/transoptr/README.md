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
