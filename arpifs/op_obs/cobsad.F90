SUBROUTINE COBSAD(KSTART,KPROF,YDSL,KSTGLO,YDGSGEOM,&
 & PGMV,PGMVS,PGFL,PB1,YDGOM)  

!**** *COBSAD* - PREPARATION FOR HORIZONTAL INTERPOLATION AT OBS. POINTS (AD code)

!     Interface.
!     ----------
!        *CALL* *COBSAD(...)

!        Explicit arguments :
!        --------------------
!         KSTART  : first element of arrays where computations are performed  (IN)
!         KPROF   : depth of work                                             (IN)
!         YDSL    : SL_STRUCT definition                                      (INOUT)
!         KSTGLO  : global offset into nproma buffer                          (IN)
!         YDGSGEOM: Grid point geometry                                       (IN)
!         PGMV    : GMV variables
!         PGMVS   : GMVS variables
!         PGFL    : GFL variables
!         PB1     : fields buffer for horiz interpolation at obs points

!     Author.
!     -------
!      Mats Hamrud and Drasko Vasiljevic  *ECMWF*
!      Original   : 92-03-31

!     Modifications.
!     --------------
!      C. Fischer   03-06-03 : add kprofe for LAM/Jo gridpoint scan
!      M.Hamrud    03-08-01 : GFL introduction
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      K. Yessad (Dec 2008): remove dummy CDLOCK + cleanings
!      K. Yessad (Jan 2010): revised code (first draft)
!      H. Hersbach(Dec 2009): Introduce perturbations in surface fields (neutral wind).
!      G.Mozdzynski (Jan 2011): OOPS cleaning, use of derived type SL_STRUCT
!      G.Mozdzynski (Feb 2011): OOPS cleaning, use of derived type TGSGEOM
!      J.Hague     21-Mar-2011 YDGOM Derived type added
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
USE YOMGC    , ONLY : TGSGEOM

!    -------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
TYPE(SL_STRUCT),   INTENT(INOUT) :: YDSL
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTGLO 
TYPE(TGSGEOM)     ,INTENT(IN)    :: YDGSGEOM
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMV(NPROMA,NFLEVG,NDIMGMV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVS(NPROMA,NDIMGMVS) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFL(NPROMA,NFLEVG,YGFL%NDIM) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PB1(YDSL%NASLB1,NFLDOBB1_TLAD) 
TYPE(TYPE_GOMALL), INTENT(INOUT) :: YDGOM

!    -------------------------------------------------------------------

INTEGER(KIND=JPIM) :: ISLCORE(KPROF)
INTEGER(KIND=JPIM) :: IBLK, IEND, IST, ILEV, JLEV, JROF,IROF,JGFL
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!    -------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('COBSAD',0,ZHOOK_HANDLE)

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

DO JROF=IST,IEND
  IROF=YDSL%NSLCORE(KSTGLO+JROF-1)
  ISLCORE(JROF)=IROF
ENDDO

!*       3.1   COPY

!*       3.1.1 GMV

DO JLEV=1,NFLEVG
!OCL NOVREC
  DO JROF=IST,IEND
    IROF=ISLCORE(JROF)
    IF (YOBB1_TLAD%LINTU) THEN
      PGMV(JROF,JLEV,YT0%MU)=PGMV(JROF,JLEV,YT0%MU)+PB1(IROF,YOBB1_TLAD%MPTRU+JLEV-1)*YDGSGEOM%GM(JROF)
    ENDIF
    IF (YOBB1_TLAD%LINTV) THEN
      PGMV(JROF,JLEV,YT0%MV)=PGMV(JROF,JLEV,YT0%MV)+PB1(IROF,YOBB1_TLAD%MPTRV+JLEV-1)*YDGSGEOM%GM(JROF)
    ENDIF
    IF (YOBB1_TLAD%LINTT) THEN
      PGMV(JROF,JLEV,YT0%MT)=PGMV(JROF,JLEV,YT0%MT)+PB1(IROF,YOBB1_TLAD%MPTRT+JLEV-1)
    ENDIF
  ENDDO
ENDDO

!*       3.1.2 GFL

IF (YOBB1_TLAD%LINTGFL) THEN
  DO JGFL=1,YDGOM%NGOMGFL
    DO JLEV=1,NFLEVG
      ILEV=YOBB1_TLAD%MPTRGFL+(JGFL-1)*NFLEVG+JLEV-1
      DO JROF=IST,IEND
        IROF=ISLCORE(JROF)
        PGFL(JROF,JLEV,YDGOM%YGOMGFL(JGFL)%MPMDL)=PGFL(JROF,JLEV,YDGOM%YGOMGFL(JGFL)%MPMDL) &
         & + PB1(IROF,ILEV)
      ENDDO
    ENDDO
  ENDDO
ENDIF

!*       3.1.3 GMVS (SURFACE PRESSURE)

IF (YOBB1_TLAD%LINTSP) THEN
  DO JROF=IST,IEND
    IROF=ISLCORE(JROF)
    PGMVS(JROF,YT0%MSP)=PGMVS(JROF,YT0%MSP)+PB1(IROF,YOBB1_TLAD%MPTRSP)
  ENDDO
ENDIF

!*       3.1.4 PHYSICAL AND CONSTANT FIELDS
! AD not yet coded.

!*       3.1.5 DIFFERENT GROUPS OF SURFACE VARIABLES

! * Surface variables (group VD=VDIAG):
!OCL NOVREC
DO JROF=IST,IEND
  IROF=ISLCORE(JROF)
  IF (YOBB1_TLAD%LINTVD_10NU) SD_VD(JROF,YSD_VD%Y10NU%MP,IBLK) &
   & =SD_VD(JROF,YSD_VD%Y10NU%MP,IBLK)+PB1(IROF,YOBB1_TLAD%MPTRVD_10NU)
  IF (YOBB1_TLAD%LINTVD_10NV) SD_VD(JROF,YSD_VD%Y10NV%MP,IBLK) &
   & =SD_VD(JROF,YSD_VD%Y10NV%MP,IBLK)+PB1(IROF,YOBB1_TLAD%MPTRVD_10NV)
ENDDO

! AD not yet coded for other groups.

!*       3.1.6 MODEL ERRORS FIELDS
! AD not yet coded.

!    -------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('COBSAD',1,ZHOOK_HANDLE)
END SUBROUTINE COBSAD
