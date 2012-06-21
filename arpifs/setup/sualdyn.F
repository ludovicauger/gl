      SUBROUTINE SUALDYN


      USE YOMCT0   , ONLY : NOPGMR   ,NPRINTLEV,LSLAG    ,LNHDYN   ,
     &            LSIDG    ,LCUD     ,LRFRIC   ,LALLOPR  ,LSITRIC
      USE YOMLUN   , ONLY : NULOUT
      USE YOMDIM   , ONLY : NDGL     ,NFLEVL   ,NFLEVG   ,NFTHER   ,
     &            NFPASS   ,NSMAX
      USE YOMDYN   , ONLY : RDIVOR   ,RDIDIV   ,RDITG    ,RDIQ     ,
     &            RDIPD    ,RDIVD    ,RDISV    ,RDISP    ,RCORDIT  ,
     &            RCORDIH  ,RCORDIF  ,GMR      ,RDUVOR   ,RDUDIV   ,
     &            RDUT     ,RDUQ     ,RDUPD    ,RDUVD    ,RDUSV    ,
     &            RDUSP    ,RDHU     ,RKRF     ,SCGMAP   ,SIALPH   ,
     &            SILNPR   ,SIDELP   ,SIRDEL   ,SITLAH   ,SITLAF   ,
     &            SIDPHI   ,SIB      ,SIMO     ,SIMI     ,SIVP     ,
     &            SIHEG    ,SIHEG2   ,SITRICA  ,SITRICB  ,SITRICC  ,
     &            SIRUB    ,S2ETA    ,RCUDWL   ,RCUDWM
      USE YOMFHD   , ONLY : RFHDVR   ,RFHDDV   ,RFHDT    ,RFHDQ    ,
     &            RFHDSV   ,RSCR     ,RSCRV    ,RSCRT    ,
     &            RSCRQ    ,RSCRS    ,RFDAL    ,RFVAL    ,
     &            RFTAL    ,RFQAL    ,RFSAL

#ifdef DOC

!**** *SUALDYN * - Routine to allocate space for dynamics

!     Purpose.
!     --------
!           Allocate space for the dynamics calc.

!**   Interface.
!     ----------
!        *CALL* *SUALDYN*

!     Explicit arguments :  None
!     --------------------
!        Called by SUALLO

!     Implicit arguments :
!     --------------------
!        Pointers of comdecks

!     Method.
!     -------
!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud *ECMWF*

!     Modifications.
!     --------------
!        Original : 95-11-20  From SUALLO
!        K. YESSAD (NOV 1995): removal of HDC horizontal diffusion scheme.
!        M. Hortal: 96-05-16 Terms for new thermodynamic equation
!        C. TEMPERTON (MAY 1996): new semi-implicit solver
!        Modified OCT 1996 by K. YESSAD: removal of variable uncentering.
!        M. TOLSTYKH (OCTOBER 1996): Fourier space horizontal diffusion
!        M. TOLSTYKH (December 1997): Bug correction for Fourier diffusion
!     ------------------------------------------------------------------

#endif
      IMPLICIT LOGICAL (L)

!     ------------------------------------------------------------------

!*       1.    ALLOCATE SPACE FOR ARRAYS.
!              --------------------------

      LLP = NPRINTLEV.GE.1 .OR. LALLOPR
      IU = NULOUT

!     Semi-implicit scheme and normal mode initialisation.
      IF (LSIDG) THEN
        ALLOCATE(SCGMAP((NSMAX+1)*(NSMAX+2)/2,3))
        IF(LLP)WRITE(IU,9) 'SCGMAP   ',SIZE(SCGMAP),SHAPE(SCGMAP)
      ENDIF
      ALLOCATE(SIALPH(NFLEVG))
      IF(LLP)WRITE(IU,9) 'SIALPH   ',SIZE(SIALPH),SHAPE(SIALPH)
      ALLOCATE(SILNPR(NFLEVG))
      IF(LLP)WRITE(IU,9) 'SILNPR   ',SIZE(SILNPR),SHAPE(SILNPR)
      ALLOCATE(SIDELP(NFLEVG))
      IF(LLP)WRITE(IU,9) 'SIDELP   ',SIZE(SIDELP),SHAPE(SIDELP)
      ALLOCATE(SIRDEL(NFLEVG))
      IF(LLP)WRITE(IU,9) 'SIRDEL   ',SIZE(SIRDEL),SHAPE(SIRDEL)
      ALLOCATE(SITLAH(0:NFLEVG))
      IF(LLP)WRITE(IU,9) 'SITLAH   ',SIZE(SITLAH),SHAPE(SITLAH)
      ALLOCATE(SITLAF(NFLEVG))
      IF(LLP)WRITE(IU,9) 'SITLAF   ',SIZE(SITLAF),SHAPE(SITLAF)
      ALLOCATE(SIDPHI(NFLEVG))
      IF(LLP)WRITE(IU,9) 'SIDPHI   ',SIZE(SIDPHI),SHAPE(SIDPHI)
      ALLOCATE(SIB(NFLEVG,NFLEVG))
      IF(LLP)WRITE(IU,9) 'SIB      ',SIZE(SIB),SHAPE(SIB)
      ALLOCATE(SIMO(NFLEVG,NFLEVG))
      IF(LLP)WRITE(IU,9) 'SIMO     ',SIZE(SIMO),SHAPE(SIMO)
      ALLOCATE(SIMI(NFLEVG,NFLEVG))
      IF(LLP)WRITE(IU,9) 'SIMI     ',SIZE(SIMI),SHAPE(SIMI)
      ALLOCATE(SIVP(NFLEVG))
      IF(LLP)WRITE(IU,9) 'SIVP     ',SIZE(SIVP),SHAPE(SIVP)
      IF (LSIDG) THEN
        ALLOCATE(SIHEG(NFLEVG,(NSMAX+1)*(NSMAX+2)/2,3))
        IF(LLP)WRITE(IU,9) 'SIHEG    ',SIZE(SIHEG),SHAPE(SIHEG)
        ALLOCATE(SIHEG2(NFLEVG,NSMAX+1,2:3))
        IF(LLP)WRITE(IU,9) 'SIHEG2   ',SIZE(SIHEG2),SHAPE(SIHEG2)
      ENDIF
      ALLOCATE(SIRUB(0:NFLEVG))
      IF(LLP)WRITE(IU,9) 'SIRUB    ',SIZE(SIRUB),SHAPE(SIRUB)
      ALLOCATE(S2ETA(NFLEVG))
      IF(LLP)WRITE(IU,9) 'S2ETA    ',SIZE(S2ETA),SHAPE(S2ETA)
      IF (LSITRIC) THEN
        ALLOCATE(SITRICA(NSMAX,NFLEVG))
        IF(LLP)WRITE(IU,9) 'SITRICA  ',SIZE(SITRICA),SHAPE(SITRICA)
        ALLOCATE(SITRICB(NSMAX,NFLEVG))
        IF(LLP)WRITE(IU,9) 'SITRICB  ',SIZE(SITRICB),SHAPE(SITRICB)
        ALLOCATE(SITRICC(NSMAX,NFLEVG))
        IF(LLP)WRITE(IU,9) 'SITRICC  ',SIZE(SITRICC),SHAPE(SITRICC)
      ENDIF

!     Horizontal diffusion scheme.
      IF (NOPGMR.EQ.2) THEN
        ALLOCATE(GMR   ((NSMAX+1)*(NSMAX+2)/2,3))
        IF(LLP)WRITE(IU,9) 'GMR      ',SIZE(GMR),SHAPE(GMR)
        ALLOCATE(RDUVOR(NFLEVL,0:NSMAX))
        IF(LLP)WRITE(IU,9) 'RDUVOR   ',SIZE(RDUVOR),SHAPE(RDUVOR)
        ALLOCATE(RDUDIV(NFLEVL,0:NSMAX))
        IF(LLP)WRITE(IU,9) 'RDUDIV   ',SIZE(RDUDIV),SHAPE(RDUDIV)
        ALLOCATE(RDUT  (NFLEVL,0:NSMAX))
        IF(LLP)WRITE(IU,9) 'RDUT     ',SIZE(RDUT),SHAPE(RDUT)
        ALLOCATE(RDUQ  (NFLEVL,0:NSMAX))
        IF(LLP)WRITE(IU,9) 'RDUQ     ',SIZE(RDUQ),SHAPE(RDUQ)
        ALLOCATE(RDUSV (NFLEVL,0:NSMAX))
        IF(LLP)WRITE(IU,9) 'RDUSV    ',SIZE(RDUSV),SHAPE(RDUSV)
        ALLOCATE(RDUSP (      0:NSMAX))
        IF(LLP)WRITE(IU,9) 'RDUSP    ',SIZE(RDUSP),SHAPE(RDUSP)
        ALLOCATE(RDHU  (NFLEVL*(2+NFTHER+NFPASS)+1,
     &   (NSMAX+1)*(NSMAX+2)/2,5))
        IF(LLP)WRITE(IU,9) 'RDHU     ',SIZE(RDHU),SHAPE(RDHU)
      ELSEIF (NOPGMR.EQ.4) THEN
        ALLOCATE(RFHDVR(NFLEVL))
        IF(LLP)WRITE(IU,9) 'RFHDVR ',SIZE(RFHDVR),SHAPE(RFHDVR)
        ALLOCATE(RFHDDV(NFLEVL))
        IF(LLP)WRITE(IU,9) 'RFHDDV ',SIZE(RFHDDV),SHAPE(RFHDDV)
        ALLOCATE(RSCR(0:NDGL+1))
        IF(LLP)WRITE(IU,9) 'RSCR   ',SIZE(RSCR),SHAPE(RSCR)
        ALLOCATE(RSCRV(0:NDGL+1))
        IF(LLP)WRITE(IU,9) 'RSCRV  ',SIZE(RSCRV),SHAPE(RSCRV)
        ALLOCATE(RFDAL(9,0:NDGL+1,0:NSMAX))
        IF(LLP)WRITE(IU,9) 'RFDAL  ',SIZE(RFDAL),SHAPE(RFDAL)
        ALLOCATE(RFVAL(9,0:NDGL+1,0:NSMAX))
        IF(LLP)WRITE(IU,9) 'RFVAL  ',SIZE(RFVAL),SHAPE(RFVAL)
        ALLOCATE(RSCRT(0:NDGL+1))
        IF(LLP)WRITE(IU,9) 'RSCRT  ',SIZE(RSCRT),SHAPE(RSCRT)
        ALLOCATE(RSCRQ(0:NDGL+1))
        IF(LLP)WRITE(IU,9) 'RSCRQ  ',SIZE(RSCRQ),SHAPE(RSCRQ)
        ALLOCATE(RSCRS(0:NDGL+1))
        IF(LLP)WRITE(IU,9) 'RSCRS  ',SIZE(RSCRS),SHAPE(RSCRS)
        ALLOCATE(RFHDT(NFLEVL))
        IF(LLP)WRITE(IU,9) 'RFHDT  ',SIZE(RFHDT),SHAPE(RFHDT)
        ALLOCATE(RFHDQ(NFLEVL))
        IF(LLP)WRITE(IU,9) 'RFHDQ  ',SIZE(RFHDQ),SHAPE(RFHDQ)
        ALLOCATE(RFHDSV(NFLEVL))
        IF(LLP)WRITE(IU,9) 'RFHDSV ',SIZE(RFHDSV),SHAPE(RFHDSV)
        IF (NFLEVG.GT.1) THEN
          ALLOCATE(RFTAL(9,0:NDGL+1,0:NSMAX))
          IF(LLP)WRITE(IU,9) 'RFTAL  ',SIZE(RFTAL),SHAPE(RFTAL)
          ALLOCATE(RFQAL(9,0:NDGL+1,0:NSMAX))
          IF(LLP)WRITE(IU,9) 'RFQAL  ',SIZE(RFQAL),SHAPE(RFQAL)
          IF (NFPASS.GT.0) THEN
            ALLOCATE(RFSAL(9,0:NDGL+1,0:NSMAX))
            IF(LLP)WRITE(IU,9) 'RFSAL  ',SIZE(RFSAL),SHAPE(RFSAL)
          ENDIF
        ENDIF
      ENDIF
      ALLOCATE(RDIVOR(NFLEVL,0:NSMAX))
      IF(LLP)WRITE(IU,9) 'RDIVOR   ',SIZE(RDIVOR),SHAPE(RDIVOR)
      ALLOCATE(RDIDIV(NFLEVL,0:NSMAX))
      IF(LLP)WRITE(IU,9) 'RDIDIV   ',SIZE(RDIDIV),SHAPE(RDIDIV)
      ALLOCATE(RDITG (NFLEVG,0:NSMAX))
      IF(LLP)WRITE(IU,9) 'RDITG    ',SIZE(RDITG),SHAPE(RDITG)
      ALLOCATE(RDIQ  (NFLEVL,0:NSMAX))
      IF(LLP)WRITE(IU,9) 'RDIQ     ',SIZE(RDIQ),SHAPE(RDIQ)
      ALLOCATE(RDISV (NFLEVL,0:NSMAX))
      IF(LLP)WRITE(IU,9) 'RDISV    ',SIZE(RDISV),SHAPE(RDISV)
      ALLOCATE(RDISP (      0:NSMAX))
      IF(LLP)WRITE(IU,9) 'RDISP    ',SIZE(RDISP),SHAPE(RDISP)
      IF(LNHDYN) THEN
        ALLOCATE(RDIPD(NFLEVL,0:NSMAX))
        IF(LLP)WRITE(IU,9) 'RDIPD    ',SIZE(RDIPD),SHAPE(RDIPD)
        ALLOCATE(RDIVD(NFLEVL,0:NSMAX))
        IF(LLP)WRITE(IU,9) 'RDIVD    ',SIZE(RDIVD),SHAPE(RDIVD)
        IF (NOPGMR.EQ.2) THEN
          ALLOCATE(RDUPD(NFLEVL,0:NSMAX))
          IF(LLP)WRITE(IU,9) 'RDUPD    ',SIZE(RDUPD),SHAPE(RDUPD)
          ALLOCATE(RDUVD(NFLEVL,0:NSMAX))
          IF(LLP)WRITE(IU,9) 'RDUVD    ',SIZE(RDUVD),SHAPE(RDUVD)
        ENDIF
      ENDIF
      ALLOCATE(RCORDIT(NFLEVG))
      IF(LLP)WRITE(IU,9) 'RCORDIT  ',SIZE(RCORDIT),SHAPE(RCORDIT)
      ALLOCATE(RCORDIH(0:NFLEVG))
      IF(LLP)WRITE(IU,9) 'RCORDIH  ',SIZE(RCORDIH),SHAPE(RCORDIH)
      ALLOCATE(RCORDIF(NFLEVG))
      IF(LLP)WRITE(IU,9) 'RCORDIF  ',SIZE(RCORDIF),SHAPE(RCORDIF)

!     RAYLEIGH FRICTION:
      IF(LRFRIC) THEN
        ALLOCATE(RKRF(NFLEVG))
        IF(LLP)WRITE(IU,9) 'RKRF   ',SIZE(RKRF),SHAPE(RKRF)
      ENDIF

!     Weights for CUD-5 derivatives.
      IF (LSLAG.AND.LCUD) THEN
        ALLOCATE(RCUDWL(-7:7))
        IF(LLP)WRITE(IU,9) 'RCUDWL   ',SIZE(RCUDWL),SHAPE(RCUDWL)
        ALLOCATE(RCUDWM(-3:6,2))
        IF(LLP)WRITE(IU,9) 'RCUDWM   ',SIZE(RCUDWM),SHAPE(RCUDWM)
      ENDIF


!     ------------------------------------------------------------------
 9    FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

      RETURN
      END SUBROUTINE SUALDYN
