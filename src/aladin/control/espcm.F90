SUBROUTINE ESPCM(CDCONF)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : LNHDYN
USE YEMCT0,ONLY: LESPCPL
USE YOMDIM   , ONLY : NFLEVG,NFLEVL,NS3D,NFD2D,NSPEC2,NSMAX
USE YEMDIM   , ONLY : NISNAX
USE YOMDYNA  , ONLY : LNH_PDVD ,LNH_GEOGW,LNHX
USE YOMDYN   , ONLY : LIMPF,TSTEP
USE YEMDYN   , ONLY : LESIDG
USE YOMMP    , ONLY : MYSETN   ,NPTRMF   ,NSPSTAF  ,NSPEC2V  ,NSPEC2VF,&
&MYSETV,NBSETSP
USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPT      ,SPSPD    ,SPSVD    , &
 & SPNHX     ,SPSP    ,SPGFL
USE YOMLUN   , ONLY : NULOUT
USE YOM_YGFL , ONLY : YGFL,YQ_NL,YQ
USE YOMLAP   , ONLY : MYMS
USE YOMSPDDH , ONLY : SPTNDSI_VOR     ,SPTNDSI_DIV     ,SPTNDSI_T     ,&
 & SPTNDHD_VOR   ,SPTNDHD_DIV   ,SPTNDHD_T     ,SPTNDHD_GFL
USE YOMLDDH  , ONLY : LRDDHDYN
USE YOMCT3,ONLY:NSTEP
USE YEMCT3,ONLY: LESWLS,EWB1,EWB2
USE YEMSPCPL, ONLY: NEDLSTSP, GT3SPBUF, NEFRSPCPL,SPNUDSP


!**** *ESPCM* - Multi tasking interface to ESPCSI/ESPNHSI/ESPCHOR

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *ESPCM(CDCONF)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)

!        Implicit arguments :
!        --------------------
!          See #include below.

!     Method.
!     -------
!       Originally, ESPCM is the Aladin duplicate of SPCM (Arpege/IFS).
!       Thanks to the complete lack of anything like the start of a specific
!       documentation, there is no true historical traceback available.
!       At the date of this comment (cf - 13/04/99), it can be said that
!       the routine should still follow rather closely its Arpege counterpart
!       but the Arpege choice to split SPC into SPCSI and SPCHOR was not
!       retained in early times in Aladin (this split is due to B-level data
!       distribution: nflevg in SPCSI; nflevl in spchor).
!       Since AL29T3 (spring 2005) the splitting into ESPCSI/ESPNHSI/ESPCHOR
!       has been implemented.

!       The reader of this routine has to be aware that ESPCM calls the
!       spectral computations by packets of m's in DM mode (one call per
!       proc).
!       Also, the option LLONEM was not implemented so far (april 99).
!       The option LLONEM=T (currently not yet coded) should be required
!       for the future option LESIDG (counterpart of the LSIDG option of
!       ARPEGE). It should be required also for the options LIMPF
!       (currently not available in ALADIN).

!     Externals.
!     ----------
!       Called by ESPCH.
!       Calls SPOS,ESPCSI, ESPNHSI, ESPCHOR.
!             TRMTOS,TRSTOM (transposition routines)

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     Author.
!     -------
!        Unknown   * ALADIN project *

!     Modifications.
!     --------------
!        Original : 87-11-24 (routine SPCM in Arpege/IFS)
!        Modified by K. YESSAD (JAN 1994): multitasking on zonal wave number.
!        Modified by R. El Khatib (94-04-06) Full-POS implementation
!        MPP Group: 95-10-01 Support for Distributed Memory version
!        L. Isaksen : 96-12-12 Merge Message Passing and SH-memory
!        K. YESSAD: 97-06-09 A-level parallelisation of FULL-POS spectral fit
!                            (plug SPOS if DM).
!        R. El Khatib : 98-01-13 (plug ESPOS if DM).
!        Phasing by M. Zitouni (98-12-10) : Remove MYSETB,NPTRMF,NSPSTAF and
!                   NPSP because they are not used
!        C. Fischer: 99-04-13 cleaning and merge ESPCSM and ESPCDM
!        C. Fischer: 00-06-20 change cdconf=N or Y to S or T
!        M. Szczech: 01-03-12 phasing->al15 (+ no more lmessp)
!        M. Szczech: 01-03-16 thermodynamical ozone
!        R. El Khatib : 01-12-06 Cleaning sm variables
!        P. Smolikova 02-09-30 : variable d4 in NH
!        R. El Khatib : 03-04-17 Harmonization espos/spos
!        A. Bogatchev : 03-05-01 B-level - no modification
!        A. Bogatchev : 03-09-24 Introducing GFL structure
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        A.Bogatchev   07-Oct-2004 removed "INTERFACE END INTEFACE" 
!                                  for aladin routines
!        K.Yessad     : Feb 2005: split ESPC into ESPCHOR,ESPCSI,ESPNHSI
!        M.Janousek   : Sep 2005: replacement of ETRMTOS/ETRSTOM by TRMTOS/TRSTOM
!        K. YESSAD: (Aug 2005). SI scheme in ALADIN done like in ARPEGE.
!        F. Taillefer : Apr 2006: replacement of ESPOS by SPOS
!        03-Dec-2007 K. Yessad     Phi-gw NH model.
!        I. Santos, I. Martinez: (Mar 2010). Variable map factor for RTM.
!     ------------------------------------------------------------------

IMPLICIT NONE

CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: INH, INHX
INTEGER(KIND=JPIM) :: IM, IEND, IMLOC, ISTA, JMLOCF, ISPEC

LOGICAL :: LLONEM
LOGICAL:: LLSPNUD

REAL(KIND=JPRB) ::  ZSPVORG(NFLEVG,MAX(NSPEC2V,NSPEC2VF))
REAL(KIND=JPRB) ::  ZSPDIVG(NFLEVG,MAX(NSPEC2V,NSPEC2VF))
REAL(KIND=JPRB) ::  ZSPTG  (NFLEVG,MAX(NSPEC2V,NSPEC2VF))
REAL(KIND=JPRB) ::  ZSPSPG (MAX(NSPEC2V,NSPEC2VF))
REAL(KIND=JPRB) ::  ZSPGFLG(NFLEVG,MAX(NSPEC2V,NSPEC2VF),MAX(1,YGFL%NUMSPFLDS))
REAL(KIND=JPRB), ALLOCATABLE :: ZSPSPDG(:,:), ZSPSVDG(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZSPNHXG(:,:)
REAL(KIND=JPRB), ALLOCATABLE ::  ZSPTNDSI_VORG(:,:), ZSPTNDSI_DIVG(:,:)
REAL(KIND=JPRB), ALLOCATABLE ::  ZSPTNDSI_TG(:,:)
REAL(KIND=JPRB), ALLOCATABLE ::  ZSPTNDHD_VORG(:,:), ZSPTNDHD_DIVG(:,:)
REAL(KIND=JPRB), ALLOCATABLE ::  ZSPTNDHD_TG(:,:)
REAL(KIND=JPRB), ALLOCATABLE ::  ZSPTNDHD_GFLG(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE ::  ZSPVOR3(:,:), ZSPVOR3G(:,:)
REAL(KIND=JPRB), ALLOCATABLE ::  ZSPDIV3(:,:), ZSPDIV3G(:,:)
REAL(KIND=JPRB), ALLOCATABLE ::  ZSPT3(:,:), ZSPT3G(:,:)
REAL(KIND=JPRB), ALLOCATABLE ::  ZSPGFL3(:,:,:), ZSPGFL3G(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE ::  ZSPSP3(:), ZSPSP3G(:)
LOGICAL, ALLOCATABLE :: LLSELECTGFL(:)

LOGICAL :: LLESPCL
INTEGER(KIND=JPIM) :: ISPEC2V, ISPGFL, IFIELDS, I3SIZE, ISTART, ISWAP1, ISWAP2, ISPTOT
INTEGER(KIND=JPIM) :: JSP, JLEV, IGT3VOR, IGT3DIV, IGT3T, IGT3Q
REAL(KIND=JPRB) :: ZINC, ZWB1, ZWB2
REAL(KIND=JPRB) :: ZEPS=1.E-10_JPRB
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "espchor.intfb.h"
#include "espcsi.intfb.h"
#include "espnhsi.intfb.h"
#include "espnhsi_geogw.intfb.h"
#include "spos.intfb.h"
#include "trmtos.intfb.h"
#include "trstom.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ESPCM',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       0.    CONTROL ALLOCATIONS
!              -------------------

IF (LNHDYN) THEN
  INH=1
  IF(LNHX) THEN
    INHX=1
  ELSE
    INHX=0
  ENDIF
ELSE
  INH=0
  INHX=0
ENDIF
ALLOCATE(ZSPSPDG(NFLEVG,MAX(NSPEC2V,NSPEC2VF)*INH))
ALLOCATE(ZSPSVDG(NFLEVG,MAX(NSPEC2V,NSPEC2VF)*INH))
ALLOCATE(ZSPNHXG(NFLEVG,MAX(NSPEC2V,NSPEC2VF)*INHX))

IF (LRDDHDYN) THEN
  ALLOCATE(ZSPTNDSI_VORG(NFLEVG,MAX(NSPEC2V,NSPEC2VF)))
  ALLOCATE(ZSPTNDSI_DIVG(NFLEVG,MAX(NSPEC2V,NSPEC2VF)))
  ALLOCATE(ZSPTNDSI_TG(NFLEVG,MAX(NSPEC2V,NSPEC2VF)))
  ALLOCATE(ZSPTNDHD_VORG(NFLEVG,MAX(NSPEC2V,NSPEC2VF)))
  ALLOCATE(ZSPTNDHD_DIVG(NFLEVG,MAX(NSPEC2V,NSPEC2VF)))
  ALLOCATE(ZSPTNDHD_TG(NFLEVG,MAX(NSPEC2V,NSPEC2VF)))
  ALLOCATE(ZSPTNDHD_GFLG(NFLEVG,MAX(NSPEC2V,NSPEC2VF),1))
ENDIF


!     ------------------------------------------------------------------

!*       1.    LOOP OVER ZONAL WAVENUMBER M.
!              -----------------------------

! LESIDG: like LSIDG but for ALADIN in the case where:
!  - large domain where the variations of the mapping factor M are large.
!  - type of projections where M is quasi constant on a latitude and
!    M can be written as a low order polynomial of mu=sin(latitude).

IF (LESIDG.OR.LIMPF) THEN
  LLONEM=.TRUE.
  ISPEC=NSPEC2VF
ELSE
  LLONEM=.FALSE.
  ISPEC=NSPEC2V
ENDIF

IF(CDCONF == 'A'.OR.CDCONF == 'F'.OR.CDCONF == 'I'.OR.&
   & CDCONF == 'P'.OR.CDCONF == 'S'.OR.CDCONF == 'T') THEN  

  IF (CDCONF == 'P') THEN

    !       * FILTERING OF FULL-POS SPECTRAL FIELDS.

    CALL SPOS

  ELSE

    !       * SEMI-IMPLICIT SCMEME AND TRANSPOSITIONS.
    !   Old way :

    CALL GSTATS(54,0)

    IF (YGFL%NUMSPFLDS > 0) THEN
      CALL TRMTOS(PSPVOR=SPVOR,PSPDIV=SPDIV,PSPT=SPT,&
       & PSPSPD=SPSPD,PSPSVD=SPSVD,PSPSNHX=SPNHX,&
       & PSPGFL=SPGFL,PSPSP=SPSP,&
       & PSPVORG=ZSPVORG,PSPDIVG=ZSPDIVG,PSPTG=ZSPTG,&
       & PSPSPDG=ZSPSPDG,PSPSVDG=ZSPSVDG,PSPSNHXG=ZSPNHXG,&
       & PSPGFLG=ZSPGFLG,PSPSPG=ZSPSPG,LDFULLM=LLONEM)
    ELSE
      CALL TRMTOS(PSPVOR=SPVOR,PSPDIV=SPDIV,PSPT=SPT,&
       & PSPSPD=SPSPD,PSPSVD=SPSVD,PSPSNHX=SPNHX,&
       & PSPSP=SPSP,&
       & PSPVORG=ZSPVORG,PSPDIVG=ZSPDIVG,PSPTG=ZSPTG,&
       & PSPSPDG=ZSPSPDG,PSPSVDG=ZSPSVDG,PSPSNHXG=ZSPNHXG,&
       & PSPSPG=ZSPSPG,LDFULLM=LLONEM)
    ENDIF


    LLESPCL=LESPCPL.AND.(MOD(NSTEP,NEFRSPCPL) == 0)
    IF (LLESPCL) THEN
      IFIELDS=NS3D*NFLEVL+NFD2D
      I3SIZE=NEDLSTSP*IFIELDS
      ISTART=0
      IF (LESWLS) THEN
        ISWAP1=ISTART+I3SIZE
        ISWAP2=ISTART
      ELSE
        ISWAP1=ISTART
        ISWAP2=ISTART+I3SIZE
      ENDIF
      IF (TSTEP > 0.0_JPRB) THEN
        ZINC=1.0_JPRB/REAL(NEFRSPCPL,JPRB)
      ELSE
        ZINC=-1.0_JPRB/REAL(NEFRSPCPL,JPRB)
      ENDIF
      ZWB1=EWB1-ZINC
      ZWB2=EWB2+ZINC
      ISPTOT=NFLEVL*NSPEC2
      LLSPNUD=(SPNUDSP > ZEPS).AND.(MYSETV==NBSETSP)
      ISPEC2V=MAX(NSPEC2V,NSPEC2VF)
      ISPGFL=MAX(1,YGFL%NUMSPFLDS)
      ALLOCATE(ZSPVOR3(NFLEVL,NSPEC2),ZSPVOR3G(NFLEVG,ISPEC2V))
      ALLOCATE(ZSPDIV3(NFLEVL,NSPEC2),ZSPDIV3G(NFLEVG,ISPEC2V))
      ALLOCATE(ZSPT3(NFLEVL,NSPEC2),ZSPT3G(NFLEVG,ISPEC2V))
      ALLOCATE(ZSPGFL3(NFLEVL,NSPEC2,ISPGFL),ZSPGFL3G(NFLEVG,ISPEC2V,ISPGFL))
      ALLOCATE(ZSPSP3(NSPEC2),ZSPSP3G(ISPEC2V))
      ALLOCATE(LLSELECTGFL(ISPGFL))
      LLSELECTGFL(:)=.FALSE.
      IF (YQ_NL%LSP) THEN
        LLSELECTGFL(YQ%MPSP)=.TRUE. 
      ENDIF

      DO JLEV=1,NFLEVL
        IGT3VOR=(JLEV-1)*NSPEC2
        IGT3DIV=ISPTOT+(JLEV-1)*NSPEC2
        IGT3T=2*ISPTOT+(JLEV-1)*NSPEC2
        IGT3Q=3*ISPTOT+(JLEV-1)*NSPEC2
        DO JSP=1,NSPEC2
          ! Vorticity
          ZSPVOR3(JLEV,JSP)=ZWB1*GT3SPBUF(ISWAP1+IGT3VOR+JSP)+&
           &ZWB2*GT3SPBUF(ISWAP2+IGT3VOR+JSP)
          ! Divergence
          ZSPDIV3(JLEV,JSP)=ZWB1*GT3SPBUF(ISWAP1+IGT3DIV+JSP)+&
           &ZWB2*GT3SPBUF(ISWAP2+IGT3DIV+JSP)
          ! Temperature
          ZSPT3(JLEV,JSP)=ZWB1*GT3SPBUF(ISWAP1+IGT3T+JSP)+&
           &ZWB2*GT3SPBUF(ISWAP2+IGT3T+JSP)
          ! Specific Humidity
          IF (YQ_NL%LSP) THEN
            ZSPGFL3(JLEV,JSP,YQ%MPSP)=ZWB1*GT3SPBUF(ISWAP1+IGT3Q+JSP)+&
             &ZWB2*GT3SPBUF(ISWAP2+IGT3Q+JSP)
          ENDIF
        ENDDO
      ENDDO
      IF (LLSPNUD) THEN
        ! Surface pressure
        DO JSP=1,NSPEC2
          ZSPSP3(JSP)=ZWB1*GT3SPBUF(ISWAP1+NS3D*NFLEVL*NSPEC2+JSP)+&
           &ZWB2*GT3SPBUF(ISWAP2+NS3D*NFLEVL*NSPEC2+JSP)
        ENDDO
      ENDIF

      IF (ANY(LLSELECTGFL)) THEN
        IF (LLSPNUD) THEN
          CALL TRMTOS(PSPVOR=ZSPVOR3,PSPDIV=ZSPDIV3,PSPT=ZSPT3,&
           & PSPGFL=ZSPGFL3,PSPSP=ZSPSP3,LDSELECT3D=LLSELECTGFL,&
           & PSPVORG=ZSPVOR3G,PSPDIVG=ZSPDIV3G,PSPTG=ZSPT3G,&
           & PSPGFLG=ZSPGFL3G,PSPSPG=ZSPSP3G)
        ELSE
          CALL TRMTOS(PSPVOR=ZSPVOR3,PSPDIV=ZSPDIV3,PSPT=ZSPT3,&
           & PSPGFL=ZSPGFL3,LDSELECT3D=LLSELECTGFL,&
           & PSPVORG=ZSPVOR3G,PSPDIVG=ZSPDIV3G,PSPTG=ZSPT3G,&
           & PSPGFLG=ZSPGFL3G)
        ENDIF
      ELSE
        IF (LLSPNUD) THEN
          CALL TRMTOS(PSPVOR=ZSPVOR3,PSPDIV=ZSPDIV3,PSPT=ZSPT3,&
           & PSPSP=ZSPSP3,&
           & PSPVORG=ZSPVOR3G,PSPDIVG=ZSPDIV3G,PSPTG=ZSPT3G,&
           & PSPSPG=ZSPSP3G)
        ELSE
          CALL TRMTOS(PSPVOR=ZSPVOR3,PSPDIV=ZSPDIV3,PSPT=ZSPT3,&
           & PSPVORG=ZSPVOR3G,PSPDIVG=ZSPDIV3G,PSPTG=ZSPT3G)
        ENDIF
      ENDIF

    ENDIF





    CALL GSTATS(54,2)

    CALL GSTATS(9,0)


    IF (LLONEM) THEN
    !   Each zonal wave number has to be treated separately

        CALL GSTATS(1029,0)
!$OMP PARALLEL DO SCHEDULE(STATIC,1) PRIVATE(JMLOCF,IM,ISTA,IEND)
        DO JMLOCF=NPTRMF(MYSETN),NPTRMF(MYSETN+1)-1
          IM=MYMS(JMLOCF)
          ISTA=NSPSTAF(IM)
          IEND=ISTA+4*(NISNAX(IM)+1)-1
          IF (LNHDYN) THEN
            IF (LNH_PDVD) THEN
              CALL ESPNHSI(CDCONF,IM,JMLOCF,ISTA,IEND,LLONEM,&
               & ZSPVORG,ZSPDIVG,ZSPTG,ZSPSPG,ZSPSPDG,ZSPSVDG)
            ELSEIF (LNH_GEOGW) THEN
              CALL ESPNHSI_GEOGW(CDCONF,IM,JMLOCF,ISTA,IEND,LLONEM,&
               & ZSPVORG,ZSPDIVG,ZSPTG,ZSPSPG,ZSPSPDG,ZSPSVDG)
            ENDIF
          ELSE
            CALL ESPCSI(CDCONF,IM,JMLOCF,ISTA,IEND,LLONEM,ZSPVORG,ZSPDIVG,ZSPTG,ZSPSPG,&
             & ZSPTNDSI_VORG,ZSPTNDSI_DIVG,ZSPTNDSI_TG)
          ENDIF 
        ENDDO
!$OMP END PARALLEL DO
        CALL GSTATS(1029,1)

    ELSE
    !   All spectral columns are done in one go

      IF (NSPEC2V > 0) THEN
        IM=-999
        IMLOC=-999
        ! * SI scheme:
        IF (LNHDYN) THEN
          IF (LNH_PDVD) THEN
            CALL ESPNHSI(CDCONF,IM,IMLOC,1,NSPEC2V,LLONEM,&  
             & ZSPVORG,ZSPDIVG,ZSPTG,ZSPSPG,ZSPSPDG,ZSPSVDG)  
          ELSEIF (LNH_GEOGW) THEN
            CALL ESPNHSI_GEOGW(CDCONF,IM,IMLOC,1,NSPEC2V,LLONEM,&  
             & ZSPVORG,ZSPDIVG,ZSPTG,ZSPSPG,ZSPSPDG,ZSPSVDG)  
          ENDIF
        ELSE
          CALL ESPCSI(CDCONF,IM,IMLOC,1,NSPEC2V,LLONEM,ZSPVORG,ZSPDIVG,ZSPTG,ZSPSPG,&
           & ZSPTNDSI_VORG,ZSPTNDSI_DIVG,ZSPTNDSI_TG)  
        ENDIF
      ENDIF
    ENDIF

    ! * Horizontal diffusion scheme:
    IF (ISPEC > 0) THEN
      CALL ESPCHOR(CDCONF,1,ISPEC,LLONEM,&
       & ZSPVORG,ZSPDIVG,ZSPTG,ZSPGFLG,ZSPSPG,ZSPSPDG,ZSPSVDG,ZSPNHXG,&
       & ZSPTNDHD_VORG,ZSPTNDHD_DIVG,ZSPTNDHD_TG,ZSPTNDHD_GFLG,&
       & ZSPVOR3G,ZSPDIV3G,ZSPT3G,ZSPGFL3G,ZSPSP3G)
    ENDIF

    IF (LLESPCL) THEN
      DEALLOCATE(ZSPVOR3,ZSPVOR3G)
      DEALLOCATE(ZSPDIV3,ZSPDIV3G)
      DEALLOCATE(ZSPT3,ZSPT3G)
      DEALLOCATE(ZSPGFL3,ZSPGFL3G)
      DEALLOCATE(ZSPSP3,ZSPSP3G)
    ENDIF

    IF (LLESPCL) THEN
      DEALLOCATE(ZSPVOR3,ZSPVOR3G)
      DEALLOCATE(ZSPDIV3,ZSPDIV3G)
      DEALLOCATE(ZSPT3,ZSPT3G)
      DEALLOCATE(ZSPGFL3,ZSPGFL3G)
      DEALLOCATE(ZSPSP3,ZSPSP3G)
      DEALLOCATE(LLSELECTGFL)
    ENDIF

    CALL GSTATS(9,2)

    CALL GSTATS(54,3)

    ! ky: this call to TRSTOM has to be moved later between ESPCSI/ESPNHSI
    !     and ESPCHOR to be consistent with what is done in SPCM.
    IF (YGFL%NUMSPFLDS > 0) THEN
      CALL TRSTOM(PSPVORG=ZSPVORG,PSPDIVG=ZSPDIVG,PSPTG=ZSPTG,&
       & PSPSPDG=ZSPSPDG,PSPSVDG=ZSPSVDG,PSPSNHXG=ZSPNHXG,&
       & PSPGFLG=ZSPGFLG,PSPSPG=ZSPSPG,&
       & PSPVOR=SPVOR,PSPDIV=SPDIV,PSPT=SPT,&
       & PSPSPD=SPSPD,PSPSVD=SPSVD,PSPSNHX=SPNHX,&
       & PSPGFL=SPGFL,PSPSP=SPSP,LDFULLM=LLONEM,LDNEEDPS=.TRUE.)
    ELSE
      CALL TRSTOM(PSPVORG=ZSPVORG,PSPDIVG=ZSPDIVG,PSPTG=ZSPTG,&
       & PSPSPDG=ZSPSPDG,PSPSVDG=ZSPSVDG,PSPSNHXG=ZSPNHXG,&
       & PSPSPG=ZSPSPG,&
       & PSPVOR=SPVOR,PSPDIV=SPDIV,PSPT=SPT,&
       & PSPSPD=SPSPD,PSPSVD=SPSVD,PSPSNHX=SPNHX,&
       & PSPSP=SPSP,LDFULLM=LLONEM,LDNEEDPS=.TRUE.)
    ENDIF
    IF (LRDDHDYN) THEN
      CALL TRSTOM(&
       & PSPVORG=ZSPTNDSI_VORG,PSPDIVG=ZSPTNDSI_DIVG,PSPTG=ZSPTNDSI_TG,&
       & PSPVOR=SPTNDSI_VOR,PSPDIV=SPTNDSI_DIV,PSPT=SPTNDSI_T,LDFULLM=LLONEM)
      IF (YGFL%NUMSPFLDS > 0) THEN
        CALL TRSTOM(&
         & PSPVORG=ZSPTNDHD_VORG,PSPDIVG=ZSPTNDHD_DIVG,PSPTG=ZSPTNDHD_TG,&
         & PSPGFLG=ZSPTNDHD_GFLG,&
         & PSPVOR=SPTNDHD_VOR,PSPDIV=SPTNDHD_DIV,PSPT=SPTNDHD_T,&
         & PSPGFL=SPTNDHD_GFL,LDFULLM=LLONEM,LDNEEDPS=.FALSE.)
      ELSE
        CALL TRSTOM(&
         & PSPVORG=ZSPTNDHD_VORG,PSPDIVG=ZSPTNDHD_DIVG,PSPTG=ZSPTNDHD_TG,&
         & PSPVOR=SPTNDHD_VOR,PSPDIV=SPTNDHD_DIV,PSPT=SPTNDHD_T,&
         & LDFULLM=LLONEM,LDNEEDPS=.FALSE.)
      ENDIF
    ENDIF

    CALL GSTATS(54,1)
    CALL GSTATS(9,3)

    CALL GSTATS(9,1)



  ENDIF

ELSE
  IF (CDCONF /= '0') THEN
    WRITE (NULOUT,*) 'CDCONF(9:9) = ', CDCONF
    CALL ABOR1('CONFIGURATION NOT ALLOWED: CHECK CDCONF')
  ENDIF
ENDIF

DEALLOCATE(ZSPSPDG)
DEALLOCATE(ZSPSVDG)
DEALLOCATE(ZSPNHXG)

IF (ALLOCATED(ZSPTNDSI_VORG)) DEALLOCATE(ZSPTNDSI_VORG)
IF (ALLOCATED(ZSPTNDSI_DIVG)) DEALLOCATE(ZSPTNDSI_DIVG)
IF (ALLOCATED(ZSPTNDSI_TG)) DEALLOCATE(ZSPTNDSI_TG)
IF (ALLOCATED(ZSPTNDHD_VORG)) DEALLOCATE(ZSPTNDHD_VORG)
IF (ALLOCATED(ZSPTNDHD_DIVG)) DEALLOCATE(ZSPTNDHD_DIVG)
IF (ALLOCATED(ZSPTNDHD_TG)) DEALLOCATE(ZSPTNDHD_TG)
IF (ALLOCATED(ZSPTNDHD_GFLG)) DEALLOCATE(ZSPTNDHD_GFLG)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ESPCM',1,ZHOOK_HANDLE)
END SUBROUTINE ESPCM
