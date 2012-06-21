      SUBROUTINE EIGSOL(KFLEVG,KNFLEVG,PA,PFR,PFI,K,PMO,KWO,PWO,KER)

!**** EIGSOL - Routine to avoid calling a routine named RG( compiler problem)

!     ------------------------------------------------------------------
      REAL PA(*),PFR(*),PFI(*),PMO(*),PWO(*)
      INTEGER KWO(*)

      CALL RG(KFLEVG,KNFLEVG,PA,PFR,PFI,K,PMO,KWO,PWO,KER)

      RETURN
      END SUBROUTINE EIGSOL
