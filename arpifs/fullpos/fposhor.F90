SUBROUTINE FPOSHOR(YDFPGEOMETRY,YDFPSUW,YDFPWSTD,YDFPSTRUCT,YDFPGEO_DEP,PBUF1,CDCONF,KFPCLI,PFP)

!**** *FPOSHOR*  - HORIZONTAL POST-PROCESSING

!     PURPOSE.
!     --------
!        PERFORM THE HORIZONTAL INTERPOLATIONS AND THE PBL DISPLACEMENT

!        Computations are DM-local if distributed memory.

!**   INTERFACE.
!     ----------
!       *CALL* *FPOSHOR*

!        EXPLICIT ARGUMENTS
!        --------------------

!     All dummy arguments are input ones.

!     PBUF1  : buffer 1 which contain the fields to interpolate
!     CDCONF : configuration of work
!     KFPCLI : level of climatology usage
!              A : vertically interpolated fields
!              P : surface physical fields & fluxes
!              I : model fields
!              G : auxilary surface gridpoint fields
!     PFP  : interpolated fields

!        IMPLICIT ARGUMENTS
!        ------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        See documentation about FULL-POS.

!     AUTHOR.
!     -------
!      RYAD EL KHATIB *METEO-FRANCE*
!      ORIGINAL : 94-04-08

!     MODIFICATIONS.
!     --------------
!      R. El Khatib : 01-08-07 Pruning options
!      R. El Khatib : 02-21-20 Fullpos B-level distribution + remove IO scheme
!      R. El Khatib : 03-04-17 Fullpos improvemnts
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!      R. El Khatib  20-May-2005 NFPWIDE moved to YOMWFPDS
!      K. Yessad: 28-02-2007 DM-environment optimisations in FULL-POS.
!      G.Mozdzynski (Jan 2011): OOPS cleaning, use of derived type SL_STRUCT
!      R. El Khatib  24-Jul-2012 LFPDISTRIB replaced by NFPDISTRIB
!      R. El Khatib 13-Dec-2012 Fullpos buffers reshaping
!      P.Marguinaud 01-Oct-2014 PREP fields interpolations
!      R. El Khatib 04-Aug-2016 protection for Boyd biperiodicization
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMFPGEO, ONLY : TFPGEO
USE YOMFPGEOMETRY, ONLY : TFPGEOMETRY
USE YOMRFPDS , ONLY : NFPVSO
USE YOMFPC   , ONLY : NFPINPHY, NFPSFXINT, NFPBOYD
USE PTRFPB2  , ONLY : NFPVT0
USE YOMFPDIM , ONLY : NFPBFIN  ,NFPBFOUT
USE EINT_MOD, ONLY : SL_STRUCT
USE YOMWFPB, ONLY : TFPWSTD, TFPSUW

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE (TFPGEOMETRY),  INTENT(IN) :: YDFPGEOMETRY
TYPE (TFPSUW),  INTENT(IN) :: YDFPSUW
TYPE (TFPWSTD),  INTENT(IN) :: YDFPWSTD
TYPE(SL_STRUCT),   INTENT(IN) :: YDFPSTRUCT
TYPE (TFPGEO),  INTENT(IN) :: YDFPGEO_DEP
REAL(KIND=JPRB)   ,INTENT(IN)    :: PBUF1(YDFPSTRUCT%NASLB1*NFPBFIN) 
CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFPCLI
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFP(YDFPGEO_DEP%NFPROMA,NFPBFOUT,YDFPGEO_DEP%NFPBLOCS)

!     ------------------------------------------------------------------

!     * working arrays:
INTEGER(KIND=JPIM) :: IL1(YDFPGEO_DEP%NFPROMA,YDFPSTRUCT%NSLWIDE+1)
INTEGER(KIND=JPIM) :: IS1(YDFPGEO_DEP%NFPROMA,YDFPSTRUCT%NSLWIDE*2)

!     Handling horizontal interpolations of physical fields : 
!     LLCLI=.T. if the field is overwritten by the climatology
!     LLNIL=.T. if the field cannot be "directly" interpolated
!     LLINT=.T. if the field is to be interpolated
!     IHINTS : number of times a field has been computed

LOGICAL :: LLCLI(NFPBFOUT), LLNIL(NFPBFOUT), LLINT(NFPBFOUT)
INTEGER(KIND=JPIM) :: IHINTS(NFPBFOUT)

INTEGER(KIND=JPIM) :: IEND, IST, JBLOC, JFLD, IERR  , IOFF

LOGICAL :: LLINTER  ! .TRUE. if actual interpolation on physical fields

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "fpcliphy.intfb.h"
#include "fpintdyn.intfb.h"
#include "fpintphy.intfb.h"
#include "fpnilphy.intfb.h"
#include "fpsampl.intfb.h"
#include "fpscaw.intfb.h"
#include "fpscax.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('FPOSHOR',0,ZHOOK_HANDLE)
ASSOCIATE(LFPOSHOR=>YDFPGEOMETRY%LFPOSHOR, &
 & NAFPB1=>YDFPSTRUCT%NASLB1, NFPWIDE=>YDFPSTRUCT%NSLWIDE, &
 & NFPBLOCS_DEP=>YDFPGEO_DEP%NFPBLOCS, NFPROMA_DEP=>YDFPGEO_DEP%NFPROMA, &
 & NFPEND_DEP=>YDFPGEO_DEP%NFPEND,NFPNUMD_DEP=>YDFPGEO_DEP%NFPNUMD)

!     ------------------------------------------------------------------

CALL GSTATS(1911,0)

!     ------------------------------------------------------------------

!*       1. PREPARATIONS
!           ------------

LLINT(:)=.FALSE.

! * Compute LLCLI:
IF (CDCONF == 'A'.OR.CDCONF == 'I') THEN
  ! * LLCLI always .F. in this case.
  LLCLI(:)=.FALSE.
ELSE
  LLCLI(:)=.FALSE.
  IF (KFPCLI > 0) THEN
    CALL FPCLIPHY(NFPBFOUT,IST,IEND,NFPROMA_DEP,NFPVSO,LDCLI=LLCLI)
  ENDIF
ENDIF

! * Compute LLNIL:
IF (CDCONF == 'A'.OR.CDCONF == 'I') THEN
  ! * LLNIL always .F. in this case.
  LLNIL(:)=.FALSE.
ELSE
  LLNIL(:)=.FALSE.
  IF (LFPOSHOR) THEN
    LLINTER=NFPINPHY > 0
    CALL FPNILPHY(NFPBFOUT,IST,IEND,NFPROMA_DEP,NFPVT0,LLINTER,LDNIL=LLNIL)
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*       2. CALCULATIONS DOING HORIZONTAL INTERPOLATIONS OR SAMPLING
!           --------------------------------------------------------

! These calculations must be done on the departure geometry DM-environment.

IS1(:,:) = HUGE(1_JPIM)

!$OMP PARALLEL PRIVATE(JBLOC,IST,IEND,IL1,IS1,LLINT,JFLD,IOFF)
!$OMP DO SCHEDULE(DYNAMIC,1)
DO JBLOC=1,NFPBLOCS_DEP

  IST =1
  IEND=NFPEND_DEP(JBLOC)
  IOFF=(JBLOC-1)*NFPROMA_DEP

  CALL FPSCAW(YDFPWSTD,YDFPSTRUCT,NFPROMA_DEP,IST,IEND,IOFF,IL1)  

  IF (CDCONF == 'A'.OR.CDCONF == 'I') THEN

    IF (LFPOSHOR) THEN
      ! Interpolate fields :  
      CALL FPINTDYN(YDFPWSTD,NAFPB1,NFPWIDE,NFPBFOUT,IST,IEND,PFP(:,:,JBLOC),PBUF1,IL1,NFPROMA_DEP,NFPBFIN,&
       & JBLOC,NFPNUMD_DEP(IOFF+IST:IOFF+IEND))
    ELSE
      ! Sampling on all fields : 
      CALL FPSAMPL(YDFPWSTD,NAFPB1,NFPWIDE,NFPBFOUT,IST,IEND,NFPROMA_DEP,NFPBFIN,PBUF1,PFP(:,:,JBLOC),IL1,&
       & LLCLI,LLINT,JBLOC)
    ENDIF

  ELSE

    IF (NFPBOYD /= 0) THEN
      ! Initialize non-interpolated fields to avoid computation on NaN values during biperiodicization : 
      DO JFLD=1,NFPBFOUT
        IF (LLCLI(JFLD).OR.LLNIL(JFLD)) THEN
          PFP(IST:IEND,JFLD,JBLOC)=0._JPRB
        ENDIF
      ENDDO
    ENDIF

    ! Compute pronostic fields : 
    IF (LFPOSHOR) THEN
      ! Interpolate fields :  
      IF (NFPSFXINT > 0) THEN
        CALL FPSCAX(YDFPWSTD,YDFPSTRUCT,NFPROMA_DEP,IST,IEND,IS1,JBLOC)  
      ENDIF
      CALL FPINTPHY(YDFPSUW,YDFPWSTD,NAFPB1,NFPWIDE,NFPBFOUT,IST,IEND,PFP(:,:,JBLOC),PBUF1,IL1,IS1,NFPROMA_DEP,NFPBFIN,&
       & LLCLI,LLNIL,LLINT,JBLOC)
    ELSE
      ! Sampling : 
      CALL FPSAMPL(YDFPWSTD,NAFPB1,NFPWIDE,NFPBFOUT,IST,IEND,NFPROMA_DEP,NFPBFIN,PBUF1,PFP(:,:,JBLOC),IL1,&
       & LLCLI,LLINT,JBLOC)
    ENDIF

  ENDIF

ENDDO
!$OMP END DO
!$OMP END PARALLEL

!     ------------------------------------------------------------------

!*       3. SOME CHECKINGS ABOUT LLCLI, LLNIL, LLINT
!           ----------------------------------------

! * Check that all fields have been computed once and only once:
IF (.NOT.(CDCONF == 'A'.OR.CDCONF == 'I')) THEN
  IERR=0
  DO JFLD=1,NFPBFOUT
    IHINTS(JFLD)=0
    IF (LLCLI(JFLD)) IHINTS(JFLD)=IHINTS(JFLD)+1
    IF (LLNIL(JFLD)) IHINTS(JFLD)=IHINTS(JFLD)+1
    IF (LLINT(JFLD)) IHINTS(JFLD)=IHINTS(JFLD)+1
    IF (IHINTS(JFLD) > 1) IERR=1
  ENDDO
  IF (IERR == 1) CALL ABOR1('FPOSHOR : INTERNAL ERROR ON IHINTS')
ENDIF

CALL GSTATS(1911,1)

!-----------------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('FPOSHOR',1,ZHOOK_HANDLE)
END SUBROUTINE FPOSHOR
