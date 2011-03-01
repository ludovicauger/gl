SUBROUTINE COBSAD(KSTART,KPROF,KSTGLO,PGM,&
 & PGMV,PGMVS,PGFL,PB1)  

!**** *COBSAD* - PREPARATION FOR HORIZONTAL INTERPOLATION AT OBS. POINTS (AD code)

!     Interface.
!     ----------
!        *CALL* *COBSAD(...)

!        Explicit arguments :
!        --------------------
!         KSTART  : first element of arrays where computations are performed  (IN)
!         KPROF   : depth of work                                             (IN)
!         KSTGLO  : global offset into nproma buffer                          (IN)
!         PGM     : mapping factor                                            (IN)
!         PGMV    : GMV variables
!         PGMVS   : GMVS variables
!         PGFL    : GFL variables
!         PB1     : fields buffer for horiz interpolation at obs points

!     Author.
!     -------
!        Mats Hamrud and Drasko Vasiljevic  *ECMWF*

!     Modifications.
!     --------------
!        Original   : 92-03-31
!     F.Bouttier  92-12-01 : Securities for small models
!     V.Casse     93-05    : cleaning and use of GT1 and GPP for CANAR
!     M.Hamrud    95-03-01 : (F90 re-write)
!     V.Casse     96-12    : interpolation in the model geometry
!     L. Isaksen  96-02-20 : Adapted for Message Passing
!     E.Andersson 97-11-17 : Introduce CIW and O3
!     E.Holm      98-01-05 : Include logical switch LSPO3 for ozone
!     Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!       - removal of LRPOLE in YOMCT0.
!       - removal of code under LRPOLE.
!       - use routine INIPEX.
!     C. Fischer   03-06-03 : add kprofe for LAM/Jo gridpoint scan
!     M.Hamrud    03-08-01 : GFL introduction
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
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
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGM(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMV(NPROMA,NFLEVG,NDIMGMV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVS(NPROMA,NDIMGMVS) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFL(NPROMA,NFLEVG,YGFL%NDIM) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PB1(NASLB1,NFLDOBB1) 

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
  IROF=NSLCORE(KSTGLO+JROF-1)
  ISLCORE(JROF)=IROF
ENDDO

!*       3.1   COPY

!*       3.1.1 GMV

DO JLEV=1,NFLEVG
!OCL NOVREC
  DO JROF=IST,IEND
    IROF=ISLCORE(JROF)
    IF (YOBB1%LINTU) PGMV(JROF,JLEV,YT0%MU)=PGMV(JROF,JLEV,YT0%MU)+PB1(IROF,YOBB1%MPTRU+JLEV-1)*PGM(JROF)
    IF (YOBB1%LINTV) PGMV(JROF,JLEV,YT0%MV)=PGMV(JROF,JLEV,YT0%MV)+PB1(IROF,YOBB1%MPTRV+JLEV-1)*PGM(JROF)
    IF (YOBB1%LINTT) PGMV(JROF,JLEV,YT0%MT)=PGMV(JROF,JLEV,YT0%MT)+PB1(IROF,YOBB1%MPTRT+JLEV-1)
  ENDDO
ENDDO

!*       3.1.2 GFL

IF (YOBB1%LINTGFL) THEN
  DO JGFL=1,NGOMGFL
    DO JLEV=1,NFLEVG
      ILEV=YOBB1%MPTRGFL+(JGFL-1)*NFLEVG+JLEV-1
      DO JROF=IST,IEND
        IROF=ISLCORE(JROF)
        PGFL(JROF,JLEV,YGOMGFL(JGFL)%MPMDL)=PGFL(JROF,JLEV,YGOMGFL(JGFL)%MPMDL) &
         & + PB1(IROF,ILEV)
      ENDDO
    ENDDO
  ENDDO
ENDIF

!*       3.1.3 GMVS (SURFACE PRESSURE)

IF (YOBB1%LINTSP) THEN
  DO JROF=IST,IEND
    IROF=ISLCORE(JROF)
    PGMVS(JROF,YT0%MSP)=PGMVS(JROF,YT0%MSP)+PB1(IROF,YOBB1%MPTRSP)
  ENDDO
ENDIF

!*       3.1.4 PHYSICAL AND CONSTANT FIELDS
! AD not yet coded.

!*       3.1.5 DIFFERENT GROUPS OF SURFACE VARIABLES

! * Surface variables (group VD=VDIAG):
!OCL NOVREC
DO JROF=IST,IEND
  IROF=ISLCORE(JROF)
  IF (YOBB1%LINTVD_10NU) SD_VD(JROF,YSD_VD%Y10NU%MP,IBLK) &
   & =SD_VD(JROF,YSD_VD%Y10NU%MP,IBLK)+PB1(IROF,YOBB1%MPTRVD_10NU)
  IF (YOBB1%LINTVD_10NV) SD_VD(JROF,YSD_VD%Y10NV%MP,IBLK) &
   & =SD_VD(JROF,YSD_VD%Y10NV%MP,IBLK)+PB1(IROF,YOBB1%MPTRVD_10NV)
ENDDO

! AD not yet coded for other groups.

!*       3.1.6 MODEL ERRORS FIELDS
! AD not yet coded.

!    -------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('COBSAD',1,ZHOOK_HANDLE)
END SUBROUTINE COBSAD
