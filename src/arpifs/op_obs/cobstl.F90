SUBROUTINE COBSTL(KSTART,KPROF,YDSL,KSTGLO,YDGSGEOM,YDOROG,&
 & PGMV,PGMVS,PGFL,PB1,YDGOM)  

!**** *COBSTL* - PREPARATION FOR HORIZONTAL INTERPOLATION AT OBS. POINTS (TL code)

!     Interface.
!     ----------
!        *CALL* *COBSTL(...)

!        Explicit arguments :
!        --------------------
!         KSTART  : first element of arrays where computations are performed  (IN)
!         KPROF   : depth of work                                             (IN)
!         YDSL    : SL_STRUCT definition                                      (INOUT)
!         KSTGLO  : global offset into nproma buffer                          (IN)
!         YDGSGEOM: Grid point geometry                                       (IN)
!         YDOROG  : Orography arrays                                          (IN)
!         PGMV    : GMV variables                                             (IN)
!         PGMVS   : GMVS variables                                            (IN)
!         PGFL    : GFL variables                                             (IN)
!         PB1     : fields buffer for horiz interpolation at obs points       (OUT)

!     Author.
!     -------
!      F. Bouttier *ECMWF*
!      Original     95-12-05 : according to cobs (Hamrud,Vasiljevic,Casse)

!     Modifications.
!     --------------
!      R. El Khatib : 01-08-07 Pruning options
!      C. Fischer   03-06-03 : add kprofe for LAM/Jo gridpoint scan
!      M.Hamrud     03-08-01 : GFL introduction
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      Y.Tremolet    18-Mar-2004 Option for model bias
!      K. Yessad (Dec 2008): remove dummy CDLOCK + cleanings
!      K. Yessad (Jan 2010): revised code (first draft)
!      H. Hersbach(Dec 2009): Introduce perturbations in surface fields (neutral wind).
!      G.Mozdzynski (Feb 2011): OOPS cleaning, use of derived types TGSGEOM and TOROG
!      J. Hague : 21-Mar-2011: YDGOM Derived type added
!    -------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDIM   , ONLY : NFLEVG   ,NPROMA 
USE YOMSC2   , ONLY : NFLDOBB1_TLAD
USE SURFACE_FIELDS_MIX, ONLY : SD_VD, YSD_VD
USE YOMGMV   , ONLY : NDIMGMV  ,NDIMGMVS ,YT0
USE YOM_YGFL , ONLY : YGFL
USE GOMS_MIX   , ONLY : TYPE_GOMALL
USE MODULE_OBB1_MIX,ONLY : YOBB1_TLAD
USE EINT_MOD , ONLY : SL_STRUCT
USE YOMGC    , ONLY : TGSGEOM  ,TOROG

!    -------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
TYPE(SL_STRUCT),   INTENT(INOUT) :: YDSL
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTGLO 
TYPE(TGSGEOM)     ,INTENT(IN)    :: YDGSGEOM
TYPE(TOROG)       ,INTENT(IN)    :: YDOROG
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGMV(NPROMA,NFLEVG,NDIMGMV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGMVS(NPROMA,NDIMGMVS) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFL(NPROMA,NFLEVG,YGFL%NDIM) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PB1(YDSL%NASLB1,NFLDOBB1_TLAD) 
TYPE(TYPE_GOMALL) ,INTENT(INOUT) :: YDGOM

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
  IROF=YDSL%NSLCORE(KSTGLO+JROF-1)
  ISLCORE(JROF)=IROF
ENDDO

DO JFLD=1,NFLDOBB1_TLAD 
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
    IF (YOBB1_TLAD%LINTU) PB1(IROF,YOBB1_TLAD%MPTRU+JLEV-1)=PGMV(JROF,JLEV,YT0%MU)*YDGSGEOM%GM(JROF)
    IF (YOBB1_TLAD%LINTV) PB1(IROF,YOBB1_TLAD%MPTRV+JLEV-1)=PGMV(JROF,JLEV,YT0%MV)*YDGSGEOM%GM(JROF)
    IF (YOBB1_TLAD%LINTT) PB1(IROF,YOBB1_TLAD%MPTRT+JLEV-1)=PGMV(JROF,JLEV,YT0%MT)
  ENDDO
ENDDO

!*       3.1.2 GFL

IF (YOBB1_TLAD%LINTGFL) THEN
  DO JGFL=1,YDGOM%NGOMGFL
    DO JLEV=1,NFLEVG
      ILEV=YOBB1_TLAD%MPTRGFL+(JGFL-1)*NFLEVG+JLEV-1
      DO JROF=IST,IEND
        IROF=ISLCORE(JROF)
        PB1(IROF,ILEV)=PGFL(JROF,JLEV,YDGOM%YGOMGFL(JGFL)%MPMDL)
      ENDDO
    ENDDO
  ENDDO
ENDIF

!*       3.1.3 GMVS (SURFACE PRESSURE)

IF (YOBB1_TLAD%LINTSP) THEN
  DO JROF=IST,IEND
    IROF=ISLCORE(JROF)
    PB1(IROF,YOBB1_TLAD%MPTRSP)=PGMVS(JROF,YT0%MSP)
  ENDDO
ENDIF

!*       3.1.4 PHYSICAL AND CONSTANT FIELDS

!     Security : no surface in vorticity model

DO JROF=IST,IEND
  IROF=ISLCORE(JROF)
  IF (YOBB1_TLAD%LINTOR) PB1(IROF,YOBB1_TLAD%MPTROR)=YDOROG%OROG(JROF)
  IF (YOBB1_TLAD%LINTCO) PB1(IROF,YOBB1_TLAD%MPTRCO)=YDGSGEOM%RCORI(JROF)
  IF (YOBB1_TLAD%LINTDL) PB1(IROF,YOBB1_TLAD%MPTRDL)=YDGSGEOM%GNORDL(JROF)
  IF (YOBB1_TLAD%LINTDM) PB1(IROF,YOBB1_TLAD%MPTRDM)=YDGSGEOM%GNORDM(JROF)
ENDDO

!*       3.1.5 DIFFERENT GROUPS OF SURFACE VARIABLES

! * Surface variables (group VD=VDIAG):
!OCL NOVREC
DO JROF=IST,IEND
  IROF=ISLCORE(JROF)
  IF (YOBB1_TLAD%LINTVD_10NU) PB1(IROF,YOBB1_TLAD%MPTRVD_10NU)=SD_VD(JROF,YSD_VD%Y10NU%MP,IBLK)
  IF (YOBB1_TLAD%LINTVD_10NV) PB1(IROF,YOBB1_TLAD%MPTRVD_10NV)=SD_VD(JROF,YSD_VD%Y10NV%MP,IBLK)
ENDDO

! TL not yet coded for other groups.

!*       3.1.6 MODEL ERRORS FIELDS
! TL not yet coded.

!    -------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('COBSTL',1,ZHOOK_HANDLE)
END SUBROUTINE COBSTL
