SUBROUTINE SUGRCLIA(LDINT,KGP,KFIRST,PFIELD,KLI)


#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMDPHY  , ONLY : NVCLIX
USE YOMGEM   , ONLY : NGPTOT   ,NGPTOTG  ,NBDYSZ   ,NLOENG   ,NSTAGP
USE YOMPHYDS , ONLY : CVCLIX   ,NFLDPTP
USE YOMMCC   , ONLY : LMCC01
USE YOMMP    , ONLY : MYPROC   ,NSTRIN
USE YOMCT0   , ONLY : NPROC    ,LOUTPUT  ,LMESSP
USE YOMTAG   , ONLY : MTAGPART
USE YOMRIP   , ONLY : NINDAT
USE YOMCST   , ONLY : RDAY
USE YOMDIM   , ONLY : NDGLG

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
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


LOGICAL,   INTENT(IN)  :: LDINT
INTEGER_M, INTENT(IN)  :: KGP,KFIRST
INTEGER_M, INTENT(OUT) :: KLI
REAL_B,    INTENT(OUT) :: PFIELD(NBDYSZ,KGP)

!     LOCAL:
INTEGER_M :: INDEX, IREP, JV, J, IDEB, IFIN, JLON, JGL, IOFF
INTEGER_M :: IDIM                      ! Number of files to read
INTEGER_M :: IYEAR, IMONTH, IDAY       ! year, month & day of the model
INTEGER_M :: IAGPIO(NVCLIX)            ! I/O control array for distribution
INTEGER_M :: IADDR(NVCLIX)             ! adress of the field in output array
INTEGER_M :: ICOUNT                    ! Number of global fields per processor for I/O
LOGICAL   :: LLFILE(2)                 ! .TRUE. if climatology file fits the model date
LOGICAL   :: LLABORT(NVCLIX)           ! .TRUE. to abort if field is missing
REAL_B    :: ZALFA                     ! coefficient for time interpolation
REAL_B    :: ZFIELDBUF(NGPTOTG)        ! global field buffer

INTEGER_M, ALLOCATABLE :: IFILE(:)     ! Identificator of files to read
INTEGER_M, ALLOCATABLE :: IUNTIN(:)    ! unit number of files to read
INTEGER_M, ALLOCATABLE :: IDATEF(:,:)  ! date of files to read
INTEGER_M, ALLOCATABLE :: IINDEX(:)    ! start index in files
INTEGER_M, ALLOCATABLE :: IMMCLI(:)    ! month of the files
REAL_B,    ALLOCATABLE :: ZFIELDG(:,:) ! global field read from climatology files

#include "fcttim.h"

!     ------------------------------------------------------------------



!*       1.    OPEN AND CHECK FILES
!              --------------------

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
  CALL BROADCINT(KLI,1,1,MTAGPART)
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
         &JV,0,NFLDPTP(IADDR(JV)),'CLIMATE','VCLIX',LLABORT(JV))
      ENDIF
    ENDDO
    IF (ALL(LLFILE).AND.LDINT) THEN
      ZFIELDBUF(:)=ZALFA*ZFIELDG(:,1) + (_ONE_-ZALFA)*ZFIELDG(:,2)
    ELSEIF (LLFILE(1)) THEN
      ZFIELDBUF(:)=ZFIELDG(:,1)
    ELSEIF (LLFILE(2)) THEN
      ZFIELDBUF(:)=ZFIELDG(:,2)
    ELSE
      ZFIELDBUF(:)=_ZERO_
    ENDIF
    IF (NPROC > 1) THEN
      CALL DISGRID_C(IAGPIO(JV),JV,0,NGPTOTG,ZFIELDBUF)
    ENDIF
    IF (LMESSP) THEN
      PFIELD(1:NGPTOT,IADDR(JV))=ZFIELDBUF(1:NGPTOT)
    ELSE
      IOFF=0
      DO JGL=1,NDGLG
        DO JLON=1,NLOENG(JGL)
          PFIELD(NSTAGP(JGL)+JLON,IADDR(JV))=ZFIELDBUF(IOFF+JLON)
        ENDDO
        IOFF=IOFF+NLOENG(JGL)
      ENDDO
    ENDIF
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


RETURN
END SUBROUTINE SUGRCLIA
