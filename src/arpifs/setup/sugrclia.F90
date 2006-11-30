SUBROUTINE SUGRCLIA(LDINT,KGP,KFIRST,PFIELD,KLI)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMDPHY  , ONLY : NVCLIX
USE YOMGEM   , ONLY : NGPTOT   ,NGPTOTG  
USE YOMPHYDS , ONLY : CVCLIX   ,NFLDPTP
USE YOMMCC   , ONLY : LMCC01
USE YOMMP    , ONLY : MYPROC   ,NSTRIN
USE YOMCT0   , ONLY : NPROC    ,LOUTPUT
USE YOMTAG   , ONLY : MTAGPART
USE YOMRIP   , ONLY : NINDAT
USE YOMCST   , ONLY : RDAY
USE MPL_MODULE

#ifdef DOC

!**** *SUGRCLIA*  - Initialize the clim. gridpoint fields from *FA*

!     Purpose.
!     --------
!           Initialize the clim. gridpoint fields from *FA*

!**   Interface.
!     ----------
!        *CALL* *SUGRCLIA(...)*

!        Explicit arguments :
!        ------------------
!         LDINT   - .TRUE. to make time interpolated fields
!         KGP     - number of fields in PFIELD
!         KFIRST  - first field to be filled in PFIELD
!         PFIELD  - array for fields
!         KLI     - Number of climatology files actually read

!        Implicit arguments :
!        --------------------
!        See 'USE MODULE' above.

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        Calls 'FA' and LFI routines.
!        Is called by SUGRIDF

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Note de travail ARPEGE Nr 12 et 17

!     Author.
!     -------
!        R. EL KHATIB *METEO-FRANCE*
!        after subroutines SUGRCLIADM and SUCACLIADM 

!     Modifications.
!     --------------
!        ORIGINAL : 00-02-16
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

! * INPUT:
INTEGER(KIND=JPIM),INTENT(IN)    :: KGP 
LOGICAL           ,INTENT(IN)    :: LDINT 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFIRST 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFIELD(NGPTOT,KGP) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KLI 
! * OUTPUT:
INTEGER(KIND=JPIM) :: INDEX, IREP, JV, J, IDEB, IFIN
INTEGER(KIND=JPIM) :: IDIM                      ! Number of files to read
INTEGER(KIND=JPIM) :: IYEAR, IMONTH, IDAY       ! year, month & day of the model
INTEGER(KIND=JPIM) :: IAGPIO(NVCLIX)            ! I/O control array for distribution
INTEGER(KIND=JPIM) :: IADDR(NVCLIX)             ! adress of the field in output array
INTEGER(KIND=JPIM) :: ICOUNT                    ! Number of global fields per processor for I/O
LOGICAL   :: LLFILE(2)                 ! .TRUE. if climatology file fits the model date
LOGICAL   :: LLABORT(NVCLIX)           ! .TRUE. to abort if field is missing
REAL(KIND=JPRB)    :: ZALFA                     ! coefficient for time interpolation
REAL(KIND=JPRB)    :: ZFIELDBUF(NGPTOTG)        ! global field buffer

INTEGER(KIND=JPIM), ALLOCATABLE :: IFILE(:)     ! Identificator of files to read
INTEGER(KIND=JPIM), ALLOCATABLE :: IUNTIN(:)    ! unit number of files to read
INTEGER(KIND=JPIM), ALLOCATABLE :: IDATEF(:,:)  ! date of files to read
INTEGER(KIND=JPIM), ALLOCATABLE :: IINDEX(:)    ! start index in files
INTEGER(KIND=JPIM), ALLOCATABLE :: IMMCLI(:)    ! month of the files
REAL(KIND=JPRB),    ALLOCATABLE :: ZFIELDG(:,:) ! global field read from climatology files
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "disgrid_c.intfb.h"
#include "openfa.intfb.h"
#include "rdgpfa.intfb.h"
#include "sutimincli.intfb.h"

#include "fcttim.h"

!     ------------------------------------------------------------------

!*       1.    OPEN AND CHECK FILES
!              --------------------

IF (LHOOK) CALL DR_HOOK('SUGRCLIA',0,ZHOOK_HANDLE)
IF (MYPROC <= NSTRIN) THEN
  IF (LDINT) THEN
    IDIM=2
    ALLOCATE(IFILE(IDIM))
    IFILE(1)=17
    IFILE(2)=18
  ELSE
    IDIM=1
    ALLOCATE(IFILE(IDIM))
    IFILE(:)=10
  ENDIF
  ALLOCATE(IUNTIN(IDIM))
  ALLOCATE(IINDEX(IDIM))
  ALLOCATE(IDATEF(11,IDIM))
  ALLOCATE(IMMCLI(IDIM))
  ALLOCATE(ZFIELDG(NGPTOTG,IDIM))
  DO J=1,IDIM
    CALL OPENFA(IFILE(J),IUNTIN(J),IDEB,IFIN,IINDEX(J),IDATEF(1,J))
    IF (IUNTIN(J) > 0) THEN
!     File exists, set the month
      IMMCLI(J)=IDATEF(2,J)
    ELSE
!     Set an impossible month
      IMMCLI(J)=-999
    ENDIF
  ENDDO
  IF (LDINT) THEN 
    IYEAR=NCCAA(NINDAT)
    IMONTH=NMM(NINDAT)
    IDAY=NDD(NINDAT)
    CALL SUTIMINCLI(IDAY,IMONTH,IYEAR,IMMCLI,NULOUT,LLFILE,ZALFA)
  ELSE
    LLFILE(:)=.TRUE.
  ENDIF
  KLI=COUNT(LLFILE)
ENDIF
IF (NSTRIN < NPROC) THEN
  CALL MPL_BROADCAST(KLI,MTAGPART,1,CDSTRING='SUGRCLIA:')
ENDIF

!*     2.    SETUP DISTRIBUTION OF FIELDS
!            ----------------------------

DO JV=1,NVCLIX
  LLABORT(JV) = CVCLIX(JV) /= ' ' .AND. .NOT.LMCC01
  IADDR(JV)=JV+KFIRST-1
ENDDO

ICOUNT=0
DO JV=1,NVCLIX
  IAGPIO(JV)=MOD(JV-1,NSTRIN)+1
  IF (IAGPIO(JV) == MYPROC) THEN
    ICOUNT=ICOUNT+1
  ENDIF
ENDDO
IF (LOUTPUT) THEN
  WRITE(NULOUT,*) 'SUGRCLIA : ICOUNT = ',ICOUNT, ' IAGPIO = '
  WRITE(NULOUT,'(15(1X,I4))') IAGPIO
ENDIF

!*     3.    READ AND DISTRIBUTE FIELDS
!            --------------------------

DO JV=1,NVCLIX
  IF (IAGPIO(JV) == MYPROC) THEN
    DO J=1,IDIM
      IF (LLFILE(J)) THEN
        INDEX=IINDEX(J)
        CALL RDGPFA(IUNTIN(J),CVCLIX(JV),IDEB,IFIN,INDEX,ZFIELDG(1,J),&
         & JV,0,NFLDPTP(IADDR(JV)),'CLIMATE','VCLIX',LLABORT(JV))  
      ENDIF
    ENDDO
    IF (ALL(LLFILE).AND.LDINT) THEN
      ZFIELDBUF(:)=ZALFA*ZFIELDG(:,1) + (1.0_JPRB-ZALFA)*ZFIELDG(:,2)
    ELSEIF (LLFILE(1)) THEN
      ZFIELDBUF(:)=ZFIELDG(:,1)
    ELSEIF (LLFILE(2)) THEN
      ZFIELDBUF(:)=ZFIELDG(:,2)
    ELSE
      ZFIELDBUF(:)=0.0_JPRB
    ENDIF
    IF (NPROC > 1) THEN
      CALL DISGRID_C(IAGPIO(JV),JV,0,NGPTOTG,ZFIELDBUF)
    ENDIF
    PFIELD(1:NGPTOT,IADDR(JV))=ZFIELDBUF(1:NGPTOT)
  ELSE 
    CALL DISGRID_C(IAGPIO(JV),JV,1,NGPTOT,PFIELD(1,IADDR(JV)))
  ENDIF
ENDDO

!*     3.  CLOSE FILES
!          ----------

IF (MYPROC <= NSTRIN) THEN
  DO J=1,IDIM
    CALL FAIRME(IREP,IUNTIN(J),'UNKNOWN')
    DEALLOCATE(IFILE)
    DEALLOCATE(IUNTIN)
    DEALLOCATE(IINDEX)
    DEALLOCATE(IDATEF)
    DEALLOCATE(IMMCLI)
    DEALLOCATE(ZFIELDG)
  ENDDO
ENDIF

IF (LHOOK) CALL DR_HOOK('SUGRCLIA',1,ZHOOK_HANDLE)
END SUBROUTINE SUGRCLIA
