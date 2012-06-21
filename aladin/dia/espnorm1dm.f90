      SUBROUTINE ESPNORM1DM(PXLOC,KLEV,PS,PAVE,PMET,KFLEV,KFLSUR,
     &                      KLEVG,KFLEVG)
      
      USE YOMMP    , ONLY : MYSETV   ,NPTRLL   ,MYPROC
      USE YOMCT0   , ONLY : NPROC
      USE YOMDIM   , ONLY : NFLEVL   ,NMSMAX   ,NSMAX    ,
     &            NSPEC2   ,NUMP
      USE YEMDIM   , ONLY : NSECPL
      USE YOMLAP   , ONLY : MYMS
      USE YEMLAP   , ONLY : NESM0    ,NPME

#ifdef DOC
!**** *ESPNORM1DM* - Compute norms in spectral space, for full-pos
!                    and in distributed memory case
!
!     Purpose.
!     --------
!        Compute the norm in spectral space for one field
!
!**   Interface.
!     ----------
!        *CALL* *ESPNORM1DM(PXLOC,KLEV,PS,PAVE,PMET,KFLEV,KFLSUR,
!    &                      KLEVG,KFLEVG)
!
!        Explicit arguments :
!        --------------------
!        PXLOC(KFLSUR,NSPEC2) : Input array                      (input)
!        KLEV              : level of computation (DM-local)     (input)
!        PS(KFLEVG)        : norm of the field                   (output)
!        PAVE              : Average over the levels             (output)
!        PMET(NSECPL)      : Metric                              (input)
!        KFLEV, KFLSUR     : first dimensioning of output and    (input)
!                            input DM-local arrays.
!        KLEVG             : level of computation (DM-global)    (input)
!        KFLEVG            : first dimensioning of output        (input)
!                            DM-global arrays
!
!        Implicit arguments :  none.
!        --------------------
!
!     Method.  inspired from routines espnormbl/espnormb & espnormdm
!     -------
!
!     Externals.
!     ----------
!      Calls ECOMMSPNORM1.
!      Called by WRSFP.
!
!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!
!     Author.
!     -------
!        Claude Fischer    *METEO-FRANCE/CNRM/GMAP*
!
!     Modifications.
!     --------------
!        Original : 97-12-11
!        Modified : 98-12-09 C.Fischer phase with cy20 (mysetb -> mysetv)
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL (L)
      REAL PXLOC(KFLSUR,NSPEC2)
      REAL PMET(NSECPL)
      REAL PS(KFLEVG)
      
      INTEGER ISMAX(0:NSMAX),ISNAX(0:NMSMAX)
      REAL ZSPL(KFLEV,NUMP)
      REAL ZSPG(KFLEVG,0:NMSMAX)
!
!-----------------------------------------------------------------------
!
!*      1. SET LOCAL VARIABLES
!
      ILEVXL = NFLEVL
      ILEV1 = NPTRLL(MYSETV)
      ILEV2 = NPTRLL(MYSETV) + ILEVXL - 1
      ISNAX(:) = 0
      ISMAX(:) = 0
      ZSPL(:,:) = 0.
      ZSPG(:,:) = 0.
!
!-----------------------------------------------------------------------
!
!*      2. COMPUTE DM-LOCAL NORM IN ZSPL
!         4 real coefficients for each spectral wavenumber (m,n)
!         ZSPL is defined locally
!
      CALL ELLIPS(NSMAX,NMSMAX,ISNAX,ISMAX)
      
      DO JLEV = 1, KLEV   ! KLEV local
        ILEVL = JLEV
        DO JMLOC = 1, NUMP
          IM = MYMS(JMLOC)
          IKN = ISNAX(IM)
          DO JN = 1, IKN+1
            ISP = NESM0(IM) + (JN-1)*4
            ISPE = NPME(IM) + (JN-1)
            ZSPL(JLEV,JMLOC) = ZSPL(JLEV,JMLOC) + PMET(ISPE) * (
     &          PXLOC(ILEVL,ISP)**2 +
     &          PXLOC(ILEVL,ISP+1)**2 +
     &          PXLOC(ILEVL,ISP+2)**2 +
     &          PXLOC(ILEVL,ISP+3)**2  )
          ENDDO   ! loop over all n's
        ENDDO   ! loop over local m's
      ENDDO   ! loop over local klev's
!
!-----------------------------------------------------------------------
!
!*      3. SEND LOCAL NORM TO THE IOMASTER PE; CREATE GLOBAL ARRAY
!     nb: routine ecommspnorm1 inspired from routine commspnorm1
!
      CALL ECOMMSPNORM1(KFLEV, KFLEVG, ZSPL, ZSPG)
!
!-----------------------------------------------------------------------
!
!*      4. COMPUTE TOTAL SUM AND AVERAGE NORM
!
      IOMASTER = MIN(NPROC,1)
      IF (MYPROC.EQ.IOMASTER) THEN
        PS(1:KLEVG) = SUM(ZSPG(1:KLEVG,:),DIM=2)
        PS(1:KLEVG) = SQRT(PS(1:KLEVG))
        PAVE = SUM(PS(1:KLEVG))
        PAVE = PAVE/REAL(KLEVG)
      ENDIF

      RETURN
      END SUBROUTINE ESPNORM1DM
