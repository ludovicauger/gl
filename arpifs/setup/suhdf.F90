#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!OCL  NOUNROLL,NOPREEX,NOEVAL
SUBROUTINE SUHDF

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NDLON    ,NFLEVL   ,NFLEVG   ,NSMAX
USE YOMGEM   , ONLY : VBH      ,VAH      ,VP00
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : NOPGMR   ,LNHDYN   ,LRFRIC
USE YOMCT0B  , ONLY : LECMWF
USE YOMDYN   , ONLY : RDIVOR    ,RDIDIV   ,RDITG    ,RDIGFL   ,&
 & RDIPD    ,RDIVD    ,RDISP    ,&
 & RCORDIT  ,RCORDIH  ,RCORDIF  ,RDUVOR   ,RDUDIV   ,&
 & RDUT     ,RDUQ     ,RDUO3    ,RDUPD    ,RDUVD    ,&
 & RDUSV    ,RDUSP    ,RKRF     ,NSREFDHU ,&
 & NSREFDH  ,REXPDH   ,HDIRVOR  ,HDIRDIV  ,HDIRT    ,&
 & HDIRQ    ,HDIRO3   ,HDIRPD   ,HDIRVD   ,&
 & HDIRSP   ,REXPDHU  ,SLEVDHU  ,SLEVDHU2 ,HDURVOR  ,&
 & HDURDIV  ,HDURT    ,HDURQ    ,HDURO3   ,HDURPD   ,&
 & HDURVD   ,HDURSV   ,HDURSP   ,FRANDH   ,SLEVDH   ,&
 & SLEVDH2  ,&
 & HHDDIV   ,HHDVOR   ,HHDT     ,HHDQ     , HHDO3   ,&
 & HHDPD    ,HHDVD    ,VPSHDOT  
USE YOMSTA   , ONLY : STPRE    ,RTSUR    ,RTTROP   ,RDTDZ1
USE YOMCST   , ONLY : RG       ,RD
USE YOMMP    , ONLY : MYLEVS
USE YOM_YGFL , ONLY :      YQ       ,YO3

#ifdef DOC

!**** *SUHDF*   - Initialize horizontal diffusion

!     Purpose.
!     --------

!         COMPUTES HORIZONTAL DIFFUSION COEFFICIENTS BY USE OF SHAPE FUNCTION
!          (copied from *SUDYN* without any change)

!         Some remarks:
!          - The code of suhdf.F90 is valid for ARPEGE, the corresponding
!            code for ALADIN is computed in suehdf.F90 (project ALD).
!          - the vertical profile computed in PDILEV and ZDILEV_VOR
!            is significantly different between ECMWF and METEO-FRANCE.
!            ZDILEV_VOR is not used at ECMWF (because in this case
!            it is always equal to PDILEV, so only PDILEV is used in
!            this case).
!          - There are some differences between the way of computing
!            PDILEV and ZDILEV_VOR between ARPEGE and ALADIN: in ALADIN 
!            there is only a subset of options available, which match
!            PDILEV=ZDILEV_VOR, so PDILEV is used (in suehdf.F90) but
!            not ZDILEV_VOR. For ALADIN, PDILEV is computed in fchdif.h,
!            this interface is used only in ALADIN but not in ARPEGE.
!          - In ARPEGE, ZMIX and ZMIX_VOR (which can be sometimes different)
!            are local arrays, but in ALADIN one uses the function PMIX
!            of fchdif.h.
!          - In ARPEGE, the case REXPDHT /= REXPDH cannot be implemented
!            because of some cases (not coded in ALADIN; for more
!            details this is the case SLEVDH2 /= SLEVDH), which forbid the
!            possibility to code REXPDHT /= REXPDH.
!          - For GFL variables, the old passive scalars are now considered
!            as obsolete features, and there are not any longer diffused;
!            GFL variables other than "q" and "O3" are not diffused.

!**   Interface.
!     ----------
!        *CALL* *SUHDF

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        Called by SUDYN.

!     Reference.
!     ----------
!        ARPEGE/ALADIN DOCUMENTATION

!     Author.
!     -------
!        G. Radnoti CNRM/GMAP MICECO

!     Modifications.
!     --------------
!        Original : 92-12-24
!        K. YESSAD: 08/03/1993. Additional horizontal diffusion
!                   on not stretched sphere.
!        JPH.PIEDELIEVRE: 93-03-25 : HORIZONTAL DIFFUSION
!        K. YESSAD: 17/02/1994. Different coefficients for T and q in
!                   horizontal diffusion.
!        K. YESSAD: 18/02/1994. New definition for PDISPE,PDICPE and
!                   new functions PDISPVOR,PDICPVOR.
!                   Change definition of constants HDIR(...), HDCR(...),
!                    now times.
!        K. YESSAD (APRIL 1994): Some cleaning + unified horizontal diffusion.
!        R. BUBNOVA(JANUARY 1995): Set up for non hydrostatic variables.
!        K. YESSAD (NOV 1995): 
!                  - Removal of HDC horizontal diffusion scheme.
!                  - NEXPDH changed into REXPDH.
!        M. Hortal: 96-05-16 Terms for the new thermodynamic equation
!        M. Hortal: 96-10-23 Change PDISPEL (for linear grid)
!        L. Isaksen: 96-12-12 Recoded to local level structure (NFLEVL)
!        A. Untch: 97-11-26 Diffusion for models with top at p<0.1hPa
!        C. Temperton: 98-10-12 Repair shallow-water equation model!
!        M. SZCZECH: 00-04-18 Horizontal diffusion for thermodynamic ozon
!        R. El Khatib : 01-08-07 Pruning options
!        M.Hamrud     : 03-08-01 GFL introduction
!        F. Vana and K. YESSAD: 03-08-25 new vertical profile of diffusion
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

#endif

IMPLICIT NONE

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZPRESH(0:NFLEVG)
REAL(KIND=JPRB) :: ZDILEV_VOR(NFLEVG)
REAL(KIND=JPRB) :: ZMIX(NFLEVG)
REAL(KIND=JPRB) :: ZMIX_VOR(NFLEVG)

INTEGER(KIND=JPIM) :: IL, ILEV, INSDH, INSDHU, ISTDV2, JL, JLEV, JLEVG, JN

LOGICAL :: LLGRID, LLMESO

REAL(KIND=JPRB) :: ZALPHA, ZBDH, ZBDHU, ZBDHUVOR, ZBDHVOR,&
 & ZDILEV, ZEFOLD, ZEFOLV, ZENSTDF, ZEPS, ZP1DH, &
 & ZP1DHU, ZP2DH, ZP2DHU, ZPB, ZPBH, ZPKDH, &
 & ZPKDHU, ZPKDHUVOR, ZPKDHVOR, ZPRES, ZPRS, &
 & ZRFH, ZRFHH, ZRFP0, ZRFPLM, ZRFTAU, ZRFZ1, &
 & ZTB, ZTBH, ZZL  
REAL(KIND=JPRB) :: ZHHDDIV, ZHHDVOR, ZHHDT, ZHHDQ,&
 & ZHHDO3, ZHHDPD, ZHHDVD  

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: PDISPE
REAL(KIND=JPRB) :: PDISPEE
REAL(KIND=JPRB) :: PDISPEL
REAL(KIND=JPRB) :: PDISPEX
REAL(KIND=JPRB) :: PDISPVOR

! * FUNCTION ARGUMENTS INTEGER SCALARS:
INTEGER(KIND=JPIM) :: KL, KMAX, KN

! * FUNCTION ARGUMENTS REAL SCALARS:
REAL(KIND=JPRB) :: PEXPDH

! * FUNCTION ARGUMENTS REAL ARRAYS:
REAL(KIND=JPRB) :: Z_PDILEV(NFLEVG)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! * HORIZONTAL DIFFUSION SHAPE FUNCTIONS:
PDISPE(KN,KMAX,PEXPDH)=( MAX ( 0.0_JPRB ,&
 & (SQRT(REAL(KN*(KN+1),JPRB)/REAL(KMAX*(KMAX+1),JPRB))-FRANDH)&
 & /(1.0_JPRB-FRANDH) ) )**PEXPDH  
PDISPVOR(KN,KMAX,PEXPDH)=( MAX ( 0.0_JPRB ,&
 & (SQRT(MAX(0.0_JPRB,REAL(KN*(KN+1)-2,JPRB)/REAL(KMAX*(KMAX+1)-2,JPRB)))-FRANDH)&
 & /(1.0_JPRB-FRANDH) ) )**PEXPDH  
PDISPEL(KN,KMAX,PEXPDH,KL)=&
 & 1.0_JPRB* (MAX(0.0_JPRB,(SQRT(REAL(KN*(KN+1),JPRB)/REAL(KMAX*(KMAX+1),JPRB)))))&
 & **PEXPDH      *(Z_PDILEV(KL)-1.0_JPRB)+&
 & 0.0_JPRB*(MAX(0.0_JPRB,(SQRT(REAL(KN*(KN+1),JPRB)/REAL(KMAX*(KMAX+1),JPRB)))))&
 & **(PEXPDH*3/2)*(Z_PDILEV(KL)-1.0_JPRB)+&
 & 1.0_JPRB*(MAX(0.0_JPRB,(SQRT(REAL(KN*(KN+1),JPRB)/REAL(KMAX*(KMAX+1),JPRB)))))&
 & **(PEXPDH    )  
PDISPEE(KN,KMAX,PEXPDH,KL)=&
 & 1.0_JPRB* (MAX(0.0_JPRB,(SQRT(REAL(KN*(KN+1),JPRB)/REAL(KMAX*(KMAX+1),JPRB)))))&
 & **PEXPDH      *(Z_PDILEV(KL)-1.0_JPRB)+&
 & 0.0_JPRB*(MAX(0.0_JPRB,(SQRT(REAL(KN*(KN+1),JPRB)/REAL(KMAX*(KMAX+1),JPRB)))))&
 & **(PEXPDH*3/2)*(Z_PDILEV(KL)-1.0_JPRB)  
PDISPEX(KN,KMAX,PEXPDH,KL)=&
 & 5._JPRB* (MAX(0.0_JPRB,(SQRT(REAL(KN*(KN+1),JPRB)/REAL(KMAX*(KMAX+1),JPRB)))))&
 & **2*MAX(9._JPRB-KL,0.0_JPRB)  

!     ------------------------------------------------------------------

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS.
!              ----------------------------

IF (LHOOK) CALL DR_HOOK('SUHDF',0,ZHOOK_HANDLE)
IF (LECMWF) THEN
  IF(NFLEVG == 19) THEN
    ZENSTDF=2._JPRB
    ISTDV2=6
  ELSE
    ZENSTDF=1.3_JPRB
    ISTDV2=MIN(9,NFLEVG)
!         ZENSTDF=SQRT(2.)
!         ISTDV2=MIN(10,NFLEVG)
  ENDIF
  LLMESO=0.5_JPRB*VAH(1) <= 10.5_JPRB
  IF(LLMESO) THEN
    WRITE(NULOUT,*) ' SUHDF: ',' Z_PDILEV COMPUTED AS FUNCTION OF PRESSURE: '
! FOR MODELS WITH TOP ABOVE 0.105hPa PDILEV INCREASES LINEARLY 
! IN LOG10(PRESSURE) FROM 1. AT 10hPa TO 16. AT 0.1hPa.
    ZPRESH(0)=VAH(0)+VBH(0)*VP00
    DO JLEV=1,NFLEVG
      ZPRESH(JLEV)=VAH(JLEV)+VBH(JLEV)*VP00
      ZPRES=0.5_JPRB*(ZPRESH(JLEV)+ZPRESH(JLEV-1))
      ZDILEV=1.0_JPRB+7.5_JPRB*(3._JPRB-LOG10(ZPRES))
      Z_PDILEV(JLEV)=MIN(16._JPRB,MAX(1.0_JPRB,ZDILEV))
    ENDDO
    WRITE(NULOUT,'(A/(5E24.14))') ' Z_PDILEV: ',(Z_PDILEV(JLEV),JLEV=1,NFLEVG)
  ELSE
    DO JLEV=1,NFLEVG
      Z_PDILEV(JLEV)=MIN(16._JPRB,ZENSTDF**MAX(0,ISTDV2-JLEV))
    ENDDO
  ENDIF
ELSE
  LLMESO=.FALSE.
  ! * provisional value of PDILEV (the final value is computed later).
  DO JLEV=1,NFLEVG
    Z_PDILEV(JLEV)=1.0_JPRB
  ENDDO
ENDIF

!     ------------------------------------------------------------------

!*       2.    UNIFIED HORIZONTAL DIFFUSION.
!              -----------------------------

LLGRID=NSMAX > (NDLON+3)/3
WRITE(NULOUT,*) ' SUHDF, LLGRID=',LLGRID,' NSMAX=',NSMAX,' NDLON=',NDLON
IF(ALLOCATED(RDIGFL)) RDIGFL(:,:,:) = 0.0_JPRB

!*       2.1   Computation of RDI[X] and RDU[X]:

WAVE_LOOP : DO JN=0,NSMAX

!*       2.1.1 3D variables:

  IF(LECMWF) THEN

    ! * warning: option LSLHD=T not coded for LECMWF=T.

    LEVEL_LOOP1 : DO JLEV=1,NFLEVL
      ILEV=MYLEVS(JLEV)
      IF (NFLEVG > 1) THEN
        IF(HDIRVOR > 1.0_JPRB) THEN
          RDIVOR(JLEV,JN)=PDISPEL(JN,NSMAX,REXPDH,ILEV)/HDIRVOR
        ELSE
          RDIVOR(JLEV,JN)=0.0_JPRB
        ENDIF
        IF(HDIRDIV > 1.0_JPRB) THEN
          IF(LLMESO.AND.(NSMAX > 200)) THEN
            RDIDIV(JLEV,JN)=(PDISPEL(JN,NSMAX,REXPDH,ILEV)+&
             & PDISPEX(JN,NSMAX,REXPDH,ILEV))/HDIRDIV  
          ELSE
            RDIDIV(JLEV,JN)=PDISPEL(JN,NSMAX,REXPDH,ILEV)/HDIRDIV
          ENDIF
        ELSE
          IF(LLMESO.AND.(NSMAX > 200)) THEN
            RDIDIV(JLEV,JN)=(PDISPEE(JN,NSMAX,REXPDH,ILEV)+&
             & PDISPEX(JN,NSMAX,REXPDH,ILEV))/HDIRVOR  
          ELSE
            RDIDIV(JLEV,JN)=PDISPEE(JN,NSMAX,REXPDH,ILEV)/HDIRVOR
          ENDIF
        ENDIF
        IF (YQ%LSP) THEN
          IF(HDIRQ  > 1.0_JPRB) THEN
            RDIGFL(JLEV,JN,YQ%MPSP)=Z_PDILEV(ILEV)*PDISPE(JN,NSMAX,REXPDH)/HDIRQ
          ENDIF
        ENDIF
        IF (YO3%LSP) THEN
          IF(HDIRO3 > 1.0_JPRB) THEN
            RDIGFL(JLEV,JN,YO3%MPSP)=Z_PDILEV(ILEV)*PDISPE(JN,NSMAX,REXPDH)/HDIRO3
          ENDIF
        ENDIF
        IF(LNHDYN) THEN
          IF(HDIRPD > 1.0_JPRB) THEN
            RDIPD(JLEV,JN)=Z_PDILEV(ILEV)*PDISPE(JN,NSMAX,REXPDH)/HDIRPD
          ELSE
            RDIPD(JLEV,JN)=0.0_JPRB
          ENDIF
          IF(HDIRVD > 1.0_JPRB) THEN
            RDIVD(JLEV,JN)=Z_PDILEV(ILEV)*PDISPE(JN,NSMAX,REXPDH)/HDIRVD
          ELSE
            RDIVD(JLEV,JN)=0.0_JPRB
          ENDIF
        ENDIF
      ELSE
!       --- Code for shallow-water equations:
        IF(HDIRVOR > 1.0_JPRB) THEN
          RDIVOR(JLEV,JN)=Z_PDILEV(ILEV)*PDISPE(JN,NSMAX,REXPDH)/HDIRVOR
        ELSE
          RDIVOR(JLEV,JN)=0.0_JPRB
        ENDIF
        IF(HDIRDIV > 1.0_JPRB) THEN
          RDIDIV(JLEV,JN)=Z_PDILEV(ILEV)*PDISPE(JN,NSMAX,REXPDH)/HDIRDIV
        ELSE
          RDIDIV(JLEV,JN)=0.0_JPRB
        ENDIF
!       --- end of code for shallow-water equations
      ENDIF
    ENDDO LEVEL_LOOP1

    DO JLEVG=1,NFLEVG
      IF(HDIRT  > 1.0_JPRB) THEN
        RDITG (JLEVG,JN)=PDISPEL(JN,NSMAX,REXPDH,JLEVG)/HDIRT
      ELSE
        RDITG(JLEVG,JN)=PDISPEE(JN,NSMAX,REXPDH,JLEVG)/HDIRVOR
      ENDIF
    ENDDO

    IF (NOPGMR == 2) THEN

      LEVEL_LOOP2 : DO JLEV=1,NFLEVL
        ILEV=MYLEVS(JLEV)
        IF(HDURVOR > 1.0_JPRB) THEN
          RDUVOR(JLEV,JN)=Z_PDILEV(ILEV)*PDISPE(JN,NSMAX,REXPDHU)/HDURVOR
        ELSE
          RDUVOR(JLEV,JN)=0.0_JPRB
        ENDIF
        IF(HDURDIV > 1.0_JPRB) THEN
          RDUDIV(JLEV,JN)=Z_PDILEV(ILEV)*PDISPE(JN,NSMAX,REXPDHU)/HDURDIV
        ELSE
          RDUDIV(JLEV,JN)=0.0_JPRB
        ENDIF
        IF(HDURT  > 1.0_JPRB) THEN
          RDUT(JLEV,JN)=Z_PDILEV(ILEV)*PDISPE(JN,NSMAX,REXPDHU)/HDURT
        ELSE
          RDUT(JLEV,JN)=0.0_JPRB
        ENDIF
        IF(HDURQ  > 1.0_JPRB) THEN
          RDUQ(JLEV,JN)=Z_PDILEV(ILEV)*PDISPE(JN,NSMAX,REXPDHU)/HDURQ
        ELSE
          RDUQ(JLEV,JN)=0.0_JPRB
        ENDIF
        IF(HDURO3 > 1.0_JPRB) THEN
          RDUO3(JLEV,JN)=Z_PDILEV(ILEV)*PDISPE(JN,NSMAX,REXPDHU)/HDURO3
        ELSE
          RDUO3(JLEV,JN)=0.0_JPRB
        ENDIF
        IF(HDURSV > 1.0_JPRB) THEN
          RDUSV(JLEV,JN)=Z_PDILEV(ILEV)*PDISPE(JN,NSMAX,REXPDHU)/HDURSV
        ELSE
          RDUSV(JLEV,JN)=0.0_JPRB
        ENDIF
        IF(LNHDYN) THEN
          IF(HDURPD > 1.0_JPRB) THEN
            RDUPD(JLEV,JN)=Z_PDILEV(ILEV)*PDISPE(JN,NSMAX,REXPDHU)/HDURPD
          ELSE
            RDUPD(JLEV,JN)=0.0_JPRB
          ENDIF
          IF(HDURVD > 1.0_JPRB) THEN
            RDUVD(JLEV,JN)=Z_PDILEV(ILEV)*PDISPE(JN,NSMAX,REXPDHU)/HDURVD
          ELSE
            RDUVD(JLEV,JN)=0.0_JPRB
          ENDIF
        ENDIF
      ENDDO LEVEL_LOOP2

    ENDIF

  ELSE

!   * GMV variables (other than T for numerical diffusion), and GFL variables.

    LEVEL_LOOP3 : DO JLEV=1,NFLEVL

!           All "RDI..." and "RDU..." arrays dimensioned with NFLEVL.

      ILEV=MYLEVS(JLEV)
      IF (NFLEVG > 1) THEN

        ZEPS=1.E-6_JPRB

        ZP1DH=MAX(2.0_JPRB*ZEPS,SLEVDH*VP00)
        ZP2DH=MIN(MAX(ZEPS,SLEVDH2*VP00),ZP1DH-ZEPS)
        INSDH=MIN(NSREFDH,NSMAX)
        IF(STPRE(ILEV) >= ZP1DH) THEN
!         * LOW LAYER (BELOW SLEVDH) :
!           THE DIFFUSION COEFFICIENT IS A(JN)
!           AND THE TRUNCATION IS NSMAX.
          ZPKDHVOR=PDISPVOR(JN,NSMAX,REXPDH)
          ZDILEV_VOR(ILEV)=1.0_JPRB
          ZPKDH=PDISPE(JN,NSMAX,REXPDH)
          Z_PDILEV(ILEV)=1.0_JPRB
        ELSEIF(STPRE(ILEV) >= ZP2DH) THEN
!         * MEDIUM LAYER :
!           THE DIFFUSION COEFFICIENT IS A(JN)/(PRESSURE-B(JN))
!           Remark: note that the case REXPDHT /= REXPDH cannot be
!           implemented in ARPEGE because of this piece of code
!           which is not present in ALADIN; of course ZDILEV_VOR
!           and PDILEV (which are required to compute ZMIX_VOR
!           and ZMIX and thus to compute the linear combination of
!           REXPDH and REXPDHT which will allow to compute the
!           equivalent of the local ALADIN variable ZREXPDH)
!           cannot be computed before ZBDHVOR and ZBDH
!           (which require the knowledge of the exponent)
!           so the equivalent of the local ALADIN variable ZREXPDH
!           cannot be computed before ZBDHVOR and ZBDH.
!           This is why, in ARPEGE, one only uses REXPDH (REXPDHT
!           is assumed to be equal to REXPDH).
          ZBDHVOR=ZP2DH*ZP1DH*&
           & (PDISPVOR(JN,INSDH,REXPDH)-PDISPVOR(JN,NSMAX,REXPDH))&
           & /MAX(ZEPS,ZP1DH*PDISPVOR(JN,INSDH,REXPDH)&
           & -ZP2DH*PDISPVOR(JN,NSMAX,REXPDH))  
          ZPKDHVOR=PDISPVOR(JN,NSMAX,REXPDH)*(ZP1DH-ZBDHVOR)&
           & /(STPRE(ILEV)-ZBDHVOR)  
          ZDILEV_VOR(ILEV)=(ZP1DH-ZBDHVOR)/(STPRE(ILEV)-ZBDHVOR)
          ZBDH=ZP2DH*ZP1DH*&
           & (PDISPE(JN,INSDH,REXPDH)-PDISPE(JN,NSMAX,REXPDH))/&
           & MAX(ZEPS,ZP1DH*PDISPE(JN,INSDH,REXPDH)&
           & -ZP2DH*PDISPE(JN,NSMAX,REXPDH))  
          ZPKDH=PDISPE(JN,NSMAX,REXPDH)*(ZP1DH-ZBDH)/(STPRE(ILEV)-ZBDH)
          Z_PDILEV(ILEV)=(ZP1DH-ZBDH)/(STPRE(ILEV)-ZBDH)
        ELSE
!         * HIGH LAYER (ABOVE SLEVDH2) :
!           THE DIFFUSION COEFFICIENT IS A(JN)/PRESSURE
!           AND THE TRUNCATION IS MIN(NSMAX,NSREFDH)
          ZPKDHVOR=PDISPVOR(JN,INSDH,REXPDH)*ZP1DH/STPRE(ILEV)
          ZDILEV_VOR(ILEV)=ZP1DH/STPRE(ILEV)
          ZPKDH=PDISPE(JN,INSDH,REXPDH)*ZP1DH/STPRE(ILEV)
          Z_PDILEV(ILEV)=ZP1DH/STPRE(ILEV)
        ENDIF
        ZMIX_VOR(ILEV)=MAX(0.0_JPRB,(VPSHDOT+1.0_JPRB-ZDILEV_VOR(ILEV))/VPSHDOT)
        ZMIX(ILEV)=MAX(0.0_JPRB,(VPSHDOT+1.0_JPRB-Z_PDILEV(ILEV))/VPSHDOT)

        ! --- case NOPGMR=2
        !     This piece of code is obsolescent and has not been updated
        !     relative to SLHD.

        IF (NOPGMR == 2) THEN
          ZP1DHU=MAX(2.0_JPRB*ZEPS,SLEVDHU*VP00)
          ZP2DHU=MIN(MAX(ZEPS,SLEVDHU2*VP00),ZP1DHU-ZEPS)
          INSDHU=MIN(NSREFDHU,NSMAX)
          IF(STPRE(ILEV) >= ZP1DHU) THEN
!                 LOW LAYER (BELOW SLEVDHU) :
!                 THE DIFFUSION COEFFICIENT IS A(JN)
!                 AND THE TRUNCATION IS NSMAX
            ZPKDHUVOR=PDISPVOR(JN,NSMAX,REXPDHU)
            ZPKDHU=PDISPE(JN,NSMAX,REXPDHU)
          ELSEIF(STPRE(ILEV) >= ZP2DHU) THEN
!                 MEDIUM LAYER :
!                 THE DIFFUSION COEFFICIENT IS A(JN)/(PRESSURE-B(JN))
            ZBDHUVOR=ZP2DHU*ZP1DHU* (PDISPVOR(JN,INSDHU,REXPDHU)&
             & -PDISPVOR(JN,NSMAX,REXPDHU))&
             & /MAX(ZEPS,ZP1DHU*PDISPVOR(JN,INSDHU,REXPDHU)&
             & -ZP2DHU*PDISPVOR(JN,NSMAX,REXPDHU))  
            ZPKDHUVOR=PDISPVOR(JN,NSMAX,REXPDHU)*&
             & (ZP1DHU-ZBDHUVOR)/(STPRE(ILEV)-ZBDHUVOR)  
            ZBDHU=ZP2DHU*ZP1DHU* (PDISPE(JN,INSDHU,REXPDHU)&
             & -PDISPE(JN,NSMAX,REXPDHU))/&
             & MAX(ZEPS,ZP1DHU*PDISPE(JN,INSDHU,REXPDHU)&
             & -ZP2DHU*PDISPE(JN,NSMAX,REXPDHU))  
            ZPKDHU=PDISPE(JN,NSMAX,REXPDHU)*(ZP1DHU-ZBDHU)/&
             & (STPRE(ILEV)-ZBDHU)  
          ELSE
!                 HIGH LAYER (ABOVE SLEVDHU2) :
!                 THE DIFFUSION COEFFICIENT IS A(JN)/PRESSURE
!                 AND THE TRUNCATION IS MIN(NSMAX,NSREFDHU)
            ZPKDHUVOR=PDISPVOR(JN,INSDHU,REXPDHU)*ZP1DHU/STPRE(ILEV)
            ZPKDHU=PDISPE(JN,INSDHU,REXPDHU)*ZP1DHU/STPRE(ILEV)
          ENDIF
        ENDIF

        ! --- end of case NOPGMR=2

      ELSE
        ! * 2D model (SLHD scheme not implemented)
        ZPKDHVOR=PDISPVOR(JN,NSMAX,REXPDH)
        ZPKDH=PDISPE(JN,NSMAX,REXPDH)
        IF (NOPGMR == 2) THEN
          ZPKDHUVOR=PDISPVOR(JN,NSMAX,REXPDHU)
          ZPKDHU=PDISPE(JN,NSMAX,REXPDHU)
        ENDIF
      ENDIF

      ! * vorticity:
      IF (HDIRVOR > 1.0_JPRB) THEN
        IF(STPRE(ILEV) >= ZP1DH) THEN
          RDIVOR(JLEV,JN)=ZPKDHVOR/HDIRVOR
        ELSE
          ZHHDVOR=ZMIX_VOR(ILEV)+(1.0_JPRB-ZMIX_VOR(ILEV))*HHDVOR
          RDIVOR(JLEV,JN)=ZPKDHVOR*ZHHDVOR/HDIRVOR
        ENDIF
      ELSE
        RDIVOR(JLEV,JN)=0.0_JPRB
      ENDIF

      ! * divergence:
      IF (HDIRDIV > 1.0_JPRB) THEN
        IF(STPRE(ILEV) >= ZP1DH) THEN
          RDIDIV(JLEV,JN)=ZPKDH/HDIRDIV
        ELSE
          ZHHDDIV=ZMIX(ILEV)+(1.0_JPRB-ZMIX(ILEV))*HHDDIV
          RDIDIV(JLEV,JN)=ZPKDH*ZHHDDIV/HDIRDIV
        ENDIF
      ELSE
        RDIDIV(JLEV,JN)=0.0_JPRB
      ENDIF

      ! -- GFL variables:

      ! * specific humidity:
      IF (YQ%LSP) THEN
        IF (HDIRQ > 1.0_JPRB) THEN
          IF(STPRE(ILEV) >= ZP1DH) THEN
            RDIGFL(JLEV,JN,YQ%MPSP)=ZPKDH/HDIRQ
          ELSE
            ZHHDQ=ZMIX(ILEV)+(1.0_JPRB-ZMIX(ILEV))*HHDQ
            RDIGFL(JLEV,JN,YQ%MPSP)=ZPKDH*ZHHDQ/HDIRQ
          ENDIF
        ELSE
          RDIGFL(JLEV,JN,YQ%MPSP)=0.0_JPRB
        ENDIF
      ENDIF

      ! * ozone:
      IF (YO3%LSP) THEN
        IF (HDIRO3 > 1.0_JPRB) THEN
          IF(STPRE(ILEV) >= ZP1DH) THEN
            RDIGFL(JLEV,JN,YO3%MPSP)=ZPKDH/HDIRO3
          ELSE
            ZHHDO3=ZMIX(ILEV)+(1.0_JPRB-ZMIX(ILEV))*HHDO3
            RDIGFL(JLEV,JN,YO3%MPSP)=ZPKDH*ZHHDO3/HDIRO3
          ENDIF
        ELSE
          RDIGFL(JLEV,JN,YO3%MPSP)=0.0_JPRB
        ENDIF
      ENDIF

      ! * other GFL variables: they are currently not diffused.

      ! -- end of GFL variables:

      ! * NH pressure departure variable:
      IF(LNHDYN) THEN
        IF (HDIRPD > 1.0_JPRB) THEN
          IF(STPRE(ILEV) >= ZP1DH) THEN
            RDIPD (JLEV,JN)=ZPKDH/HDIRPD
          ELSE
            ZHHDPD=ZMIX(ILEV)+(1.0_JPRB-ZMIX(ILEV))*HHDPD
            RDIPD (JLEV,JN)=ZPKDH*ZHHDPD/HDIRPD
          ENDIF
        ELSE
          RDIPD (JLEV,JN)=0.0_JPRB
        ENDIF
      ENDIF

      ! * NH vertical divergence variable:
      IF(LNHDYN) THEN
        IF (HDIRVD > 1.0_JPRB) THEN
          IF(STPRE(ILEV) >= ZP1DH) THEN
            RDIVD (JLEV,JN)=ZPKDH/HDIRVD
          ELSE
            ZHHDVD=ZMIX(ILEV)+(1.0_JPRB-ZMIX(ILEV))*HHDVD
            RDIVD (JLEV,JN)=ZPKDH*ZHHDVD/HDIRVD
          ENDIF
        ELSE
          RDIVD (JLEV,JN)=0.0_JPRB
        ENDIF
      ENDIF

      ! --- case NOPGMR=2
      !     This piece of code is obsolescent and has not been updated
      !     relative to SLHD.

      IF (NOPGMR == 2) THEN

        IF (HDURVOR > 1.0_JPRB) THEN
          RDUVOR(JLEV,JN)=ZPKDHUVOR/HDURVOR
        ELSE
          RDUVOR(JLEV,JN)=0.0_JPRB
        ENDIF
        IF (HDURDIV > 1.0_JPRB) THEN
          RDUDIV(JLEV,JN)=ZPKDHU/HDURDIV
        ELSE
          RDUDIV(JLEV,JN)=0.0_JPRB
        ENDIF
        IF (HDURT > 1.0_JPRB) THEN
          RDUT  (JLEV,JN)=ZPKDHU/HDURT
        ELSE
          RDUT  (JLEV,JN)=0.0_JPRB
        ENDIF
        IF (HDURQ > 1.0_JPRB) THEN
          RDUQ  (JLEV,JN)=ZPKDHU/HDURQ
        ELSE
          RDUQ  (JLEV,JN)=0.0_JPRB
        ENDIF
        IF (HDURO3 > 1.0_JPRB) THEN
          RDUO3 (JLEV,JN)=ZPKDHU/HDURO3
        ELSE
          RDUO3 (JLEV,JN)=0.0_JPRB
        ENDIF
        IF (HDURSV > 1.0_JPRB) THEN
          RDUSV (JLEV,JN)=ZPKDHU/HDURSV
        ELSE
          RDUSV (JLEV,JN)=0.0_JPRB
        ENDIF
        IF(LNHDYN) THEN
          IF (HDURPD > 1.0_JPRB) THEN
            RDUPD (JLEV,JN)=ZPKDHU/HDURPD
          ELSE
            RDUPD (JLEV,JN)=0.0_JPRB
          ENDIF
          IF (HDURVD > 1.0_JPRB) THEN
            RDUVD (JLEV,JN)=ZPKDHU/HDURVD
          ELSE
            RDUVD (JLEV,JN)=0.0_JPRB
          ENDIF
        ENDIF

      ENDIF

      ! --- end of case NOPGMR=2

    ENDDO LEVEL_LOOP3

!   * Temperature for numerical diffusion:

    LEVEL_LOOP4 : DO JLEVG=1,NFLEVG

!           All "RDI..." and "RDU..." arrays dimensioned with NFLEVG.

      IF (NFLEVG > 1) THEN

        ZEPS=1.E-6_JPRB

        ZP1DH=MAX(2.0_JPRB*ZEPS,SLEVDH*VP00)
        ZP2DH=MIN(MAX(ZEPS,SLEVDH2*VP00),ZP1DH-ZEPS)
        INSDH=MIN(NSREFDH,NSMAX)
        IF(STPRE(JLEVG) >= ZP1DH) THEN
!         * LOW LAYER (BELOW SLEVDH) :
!           THE DIFFUSION COEFFICIENT IS A(JN)
!           AND THE TRUNCATION IS NSMAX
          ZPKDH=PDISPE(JN,NSMAX,REXPDH)
          Z_PDILEV(JLEVG)=1.0_JPRB
        ELSEIF(STPRE(JLEVG) >= ZP2DH) THEN
!         * MEDIUM LAYER :
!           THE DIFFUSION COEFFICIENT IS A(JN)/(PRESSURE-B(JN))
          ZBDH=ZP2DH*ZP1DH*&
           & (PDISPE(JN,INSDH,REXPDH)-PDISPE(JN,NSMAX,REXPDH))/&
           & MAX(ZEPS,ZP1DH*PDISPE(JN,INSDH,REXPDH)&
           & -ZP2DH*PDISPE(JN,NSMAX,REXPDH))  
          ZPKDH=PDISPE(JN,NSMAX,REXPDH)*(ZP1DH-ZBDH)/(STPRE(JLEVG)-ZBDH)
          Z_PDILEV(JLEVG)=(ZP1DH-ZBDH)/(STPRE(JLEVG)-ZBDH)
        ELSE
!         * HIGH LAYER (ABOVE SLEVDH2) :
!           THE DIFFUSION COEFFICIENT IS A(JN)/PRESSURE
!           AND THE TRUNCATION IS MIN(NSMAX,NSREFDH)
          ZPKDH=PDISPE(JN,INSDH,REXPDH)*ZP1DH/STPRE(JLEVG)
          Z_PDILEV(JLEVG)=ZP1DH/STPRE(JLEVG)
        ENDIF
        ZMIX(JLEVG)=MAX(0.0_JPRB,(VPSHDOT+1.0_JPRB-Z_PDILEV(JLEVG))/VPSHDOT)

      ELSE
        ! * 2D model (SLHD scheme not implemented)
        ZPKDH=PDISPE(JN,NSMAX,REXPDH)
      ENDIF

      IF (HDIRT > 1.0_JPRB) THEN
        IF(STPRE(JLEVG) >= ZP1DH) THEN
          RDITG  (JLEVG,JN)=ZPKDH/HDIRT
        ELSE
          ZHHDT=ZMIX(JLEVG)+(1.0_JPRB-ZMIX(JLEVG))*HHDT
          RDITG  (JLEVG,JN)=ZPKDH*ZHHDT/HDIRT
        ENDIF
      ELSE
        RDITG  (JLEVG,JN)=0.0_JPRB
      ENDIF

    ENDDO LEVEL_LOOP4

  ENDIF

!*       2.1.2 2D variables:

  ! Remark: no diffusion is generally done on this variable,
  ! so the SLHD scheme has not been implemented.

  IF (HDIRSP > 1.0_JPRB) THEN
    RDISP(JN)=PDISPE(JN,NSMAX,REXPDH)/HDIRSP
  ELSE
    RDISP(JN)=0.0_JPRB
  ENDIF

  IF (NOPGMR == 2) THEN

    IF (HDURSP > 1.0_JPRB) THEN
      RDUSP(JN)=PDISPE(JN,NSMAX,REXPDHU)/HDURSP
    ELSE
      RDUSP(JN)=0.0_JPRB
    ENDIF

  ENDIF

ENDDO WAVE_LOOP

!*       2.2   Diagnostic of e-folding time:

IF(LECMWF) THEN
  DO JL=NFLEVL,1,-1
    IL=MYLEVS(JL)
    IF (IL <= ISTDV2) THEN
      IF(RDIVOR(JL,NSMAX) > 1E-7_JPRB) THEN
        ZEFOLV=1.0_JPRB/RDIVOR(JL,NSMAX)/3600._JPRB
      ELSE
        ZEFOLV=0._JPRB
      ENDIF
      IF(RDIDIV(JL,NSMAX) > 1E-7_JPRB) THEN
        ZEFOLD=1.0_JPRB/RDIDIV(JL,NSMAX)/3600._JPRB
      ELSE
        ZEFOLD=0._JPRB
      ENDIF
      WRITE(NULOUT,*) '  E-FOLDING TIME FOR VORTICITY=',ZEFOLV,&
       & ' HOURS AT LEVEL ',IL  
      WRITE(NULOUT,*) '    FOR DIVERGENCE=',ZEFOLD
    ENDIF
  ENDDO
ENDIF

!*       2.3   Computation of RCORDIT:

IF (NFLEVG > 1) THEN
  ZALPHA=-RDTDZ1*RD/RG
  RCORDIH(0)=0._JPRB
  DO JLEV=1,NFLEVG
    ZPB=0.5_JPRB*(VAH(JLEV)+VAH(JLEV-1)+(VBH(JLEV)+VBH(JLEV-1))*VP00)
    ZPBH=VAH(JLEV)+VBH(JLEV)*VP00
    ZTB=RTSUR*(ZPB/VP00)**ZALPHA
    ZTBH=RTSUR*(ZPBH/VP00)**ZALPHA
    RCORDIF(JLEV)=0.5_JPRB*(VBH(JLEV)+VBH(JLEV-1))*ZALPHA*ZTB*VP00/ZPB
    RCORDIH(JLEV)=VBH(JLEV)*ZALPHA*ZTBH*VP00/ZPBH
    IF (ZTB > RTTROP) THEN
      ZZL=0.5_JPRB*(VBH(JLEV)+VBH(JLEV-1))*ZALPHA*ZTB*VP00/ZPB
    ELSE
      ZZL=0._JPRB
    ENDIF
    RCORDIT(JLEV)=ZZL
  ENDDO
ELSE
  RCORDIT(1)=1._JPRB
ENDIF

!     ------------------------------------------------------------------

!*       3.    RAYLEIGH FRICTION
!              -----------------

! * Remark: this piece of code is fully consistent with
!   lvertfe=F, ndlnpr=0, laprxpk=T
!   where prehyd(l)=0.5*prehyd(lbar-1)+0.5*prehyd(lbar)
!   and not completely consistent with the other cases
!   for lvertfe,ndlnpr,laprxpk.

IF(LRFRIC) THEN
  ZRFHH=7._JPRB
  ZRFP0=1.e+5_JPRB
  ZRFZ1=61._JPRB
  ZRFH =7.7_JPRB
  ZRFTAU=3._JPRB*86400._JPRB

! Rayleigh friction only for p < 9.9hPa!
  ZRFPLM=990._JPRB

  RKRF(:)=0.0_JPRB
  IF(0.5_JPRB*VAH(1) < ZRFPLM) THEN
    ZPRESH(0)=VAH(0)+VBH(0)*VP00
    DO JLEV=1,NFLEVG
      ZPRESH(JLEV)=VAH(JLEV)+VBH(JLEV)*VP00
      ZPRS=0.5_JPRB*(ZPRESH(JLEV)+ZPRESH(JLEV-1))
      IF(ZPRS < ZRFPLM) then
        RKRF(JLEV)=(1.0_JPRB-TANH((ZRFZ1-ZRFHH*LOG(ZRFP0/ZPRS))/ZRFH))/ZRFTAU
      ENDIF
    ENDDO
  ELSE
    LRFRIC=.FALSE.
    WRITE(UNIT=NULOUT,FMT='('' NO RAYLEIGH FRICTION APPLIED ''&
     & ,''BECAUSE THE TOP OF THE MODEL IS BELOW '',F4.2 &
     & ,''hPa. LRFRIC SET TO FALSE!'')')  ZRFPLM/100._JPRB  
  ENDIF
  WRITE(NULOUT,*) ' RAYLEIGH FRICTION: RKRF(JLEV)'
  WRITE(NULOUT,'(5E24.14)')  (RKRF(JLEV),JLEV=1,NFLEVG)
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUHDF',1,ZHOOK_HANDLE)
END SUBROUTINE SUHDF
