SUBROUTINE COBSTL(KSTART,KPROF,KSTGLO,&
 & PGNORDL,PGNORDM,PGM,POROG,PRCORI,&
 & PGMV,PGMVS,PGFL,PB1)  

!**** *COBSTL* - PREPARATION FOR HORIZONTAL INTERPOLATION AT OBS. POINTS (TL code)

!     Interface.
!     ----------
!        *CALL* *COBSTL(...)

!        Explicit arguments :
!        --------------------
!         KSTART  : first element of arrays where computations are performed  (IN)
!         KPROF   : depth of work                                             (IN)
!         KSTGLO  : global offset into nproma buffer                          (IN)
!         PGNORDL : cf. GNORDL in YOMGC                                       (IN)
!         PGNORDM : cf. GNORDM in YOMGC                                       (IN)
!         PGM     : mapping factor                                            (IN)
!         POROG   : grid-point surface orography                              (IN)
!         PRCORI  : Coriolis parameter                                        (IN)
!         PGMV    : GMV variables                                             (IN)
!         PGMVS   : GMVS variables                                            (IN)
!         PGFL    : GFL variables                                             (IN)
!         PB1     : fields buffer for horiz interpolation at obs points       (OUT)

!     Author.
!     -------
!        F. Bouttier *ECMWF*

!     Modifications.
!     --------------
!      Original     95-12-05 : according to cobs (Hamrud,Vasiljevic,Casse)
!      L. Isaksen   96-02-20 : NFLEV --> NFLEVG
!      E. Andersson 97-11-17 : Introduce CIW and O3
!      E.Holm       98-01-05 : Include logical switch LSPO3 for ozone
!      Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!       - removal of LRPOLE in YOMCT0.
!       - removal of code under LRPOLE.
!       - use routine INIPEX.
!      P.Moll       99-08-03 : implementation of achmt in cy21t1
!      P.Viterbo    99-09-01 : Surface tiles
!      R. El Khatib : 01-08-07 Pruning options
!     C. Fischer   03-06-03 : add kprofe for LAM/Jo gridpoint scan
!      M.Hamrud     03-08-01 : GFL introduction
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        Y.Tremolet    18-Mar-2004 Option for model bias
!     K. Yessad (Dec 2008): remove dummy CDLOCK + cleanings
!     K. Yessad (Jan 2010): revised code (first draft)
!     H. Hersbach(Dec 2009): Introduce perturbations in surface fields (neutral wind).
!    -------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDIM   , ONLY : NFLEVG   ,NPROMA 
USE YOMSC2   , ONLY : NFLDOBB1
USE SURFACE_FIELDS_MIX, ONLY : SD_VD, YSD_VD
USE YOMMP    , ONLY : NSLCORE  ,NASLB1
USE YOMGMV   , ONLY : NDIMGMV  ,NDIMGMVS ,YT0
USE YOM_YGFL , ONLY : YGFL
USE GOMS_MIX , ONLY : NGOMGFL,YGOMGFL
USE MODULE_OBB1_MIX,ONLY : YOBB1

!    -------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTGLO 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGNORDL(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGNORDM(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGM(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROG(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRCORI(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGMV(NPROMA,NFLEVG,NDIMGMV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGMVS(NPROMA,NDIMGMVS) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFL(NPROMA,NFLEVG,YGFL%NDIM) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PB1(NASLB1,NFLDOBB1) 

!    -------------------------------------------------------------------

INTEGER(KIND=JPIM) :: ISLCORE(KPROF)
INTEGER(KIND=JPIM) :: IBLK, IEND, IST, ILEV, JFLD, JLEV, JROF,IROF,JGFL
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!    -------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('COBSTL',0,ZHOOK_HANDLE)

!    -------------------------------------------------------------------

!*       1.    SET-UP.
!              ------

IST   = KSTART
IEND  = KPROF
IBLK=(KSTGLO-1)/NPROMA+1

!    -------------------------------------------------------------------

!*       2.    Interface to global arrays.
!              --------------------------

! nothing to do there for the time being.

!    -------------------------------------------------------------------

!*       3.    FILL OBBUFFERS.
!              --------------

!*       3.0   PRESET PB1 (that it is strange !)

! * Preset PB1 in case not all fields are filled to
!   avoid floating point errors in subsequent code
DO JROF=IST,IEND
  IROF=NSLCORE(KSTGLO+JROF-1)
  ISLCORE(JROF)=IROF
ENDDO

DO JFLD=1,NFLDOBB1 
  DO JROF=IST,IEND
    IROF=ISLCORE(JROF)
    PB1(IROF,JFLD)=0.0_JPRB
  ENDDO
ENDDO

!*       3.1   COPY

!*       3.1.1 GMV

DO JLEV=1,NFLEVG
!OCL NOVREC
  DO JROF=IST,IEND
    IROF=ISLCORE(JROF)
    IF (YOBB1%LINTU) PB1(IROF,YOBB1%MPTRU+JLEV-1)=PGMV(JROF,JLEV,YT0%MU)*PGM(JROF)
    IF (YOBB1%LINTV) PB1(IROF,YOBB1%MPTRV+JLEV-1)=PGMV(JROF,JLEV,YT0%MV)*PGM(JROF)
    IF (YOBB1%LINTT) PB1(IROF,YOBB1%MPTRT+JLEV-1)=PGMV(JROF,JLEV,YT0%MT)
  ENDDO
ENDDO

!*       3.1.2 GFL

IF (YOBB1%LINTGFL) THEN
  DO JGFL=1,NGOMGFL
    DO JLEV=1,NFLEVG
      ILEV=YOBB1%MPTRGFL+(JGFL-1)*NFLEVG+JLEV-1
      DO JROF=IST,IEND
        IROF=ISLCORE(JROF)
        PB1(IROF,ILEV)=PGFL(JROF,JLEV,YGOMGFL(JGFL)%MPMDL)
      ENDDO
    ENDDO
  ENDDO
ENDIF

!*       3.1.3 GMVS (SURFACE PRESSURE)

IF (YOBB1%LINTSP) THEN
  DO JROF=IST,IEND
    IROF=ISLCORE(JROF)
    PB1(IROF,YOBB1%MPTRSP)=PGMVS(JROF,YT0%MSP)
  ENDDO
ENDIF

!*       3.1.4 PHYSICAL AND CONSTANT FIELDS

!     Security : no surface in vorticity model

DO JROF=IST,IEND
  IROF=ISLCORE(JROF)
  IF (YOBB1%LINTOR) PB1(IROF,YOBB1%MPTROR)=POROG(JROF)
  IF (YOBB1%LINTCO) PB1(IROF,YOBB1%MPTRCO)=PRCORI(JROF)
  IF (YOBB1%LINTDL) PB1(IROF,YOBB1%MPTRDL)=PGNORDL(JROF)
  IF (YOBB1%LINTDM) PB1(IROF,YOBB1%MPTRDM)=PGNORDM(JROF)
ENDDO

!*       3.1.5 DIFFERENT GROUPS OF SURFACE VARIABLES

! * Surface variables (group VD=VDIAG):
!OCL NOVREC
DO JROF=IST,IEND
  IROF=ISLCORE(JROF)
  IF (YOBB1%LINTVD_10NU) PB1(IROF,YOBB1%MPTRVD_10NU)=SD_VD(JROF,YSD_VD%Y10NU%MP,IBLK)
  IF (YOBB1%LINTVD_10NV) PB1(IROF,YOBB1%MPTRVD_10NV)=SD_VD(JROF,YSD_VD%Y10NV%MP,IBLK)
ENDDO

! TL not yet coded for other groups.

!*       3.1.6 MODEL ERRORS FIELDS
! TL not yet coded.

!    -------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('COBSTL',1,ZHOOK_HANDLE)
END SUBROUTINE COBSTL
