SUBROUTINE SUSLAD1(YDGEOMETRY)

!**** *SUSLAD1*  Initialise data structures for SL adjoint

!     Purpose.
!     -------
!           Initialise NGPTOTAD and NADCORE required for SL adjoint.
!           NGPTOTAD represents the number of grid points spanning 
!           a standard width halo around this processors core points.
!           NADCORE are the offsets of the above points in a double
!           standard width semi-langrangian buffer.
!           Note the great care is taken that these data structures 
!           contain no duplicate points (i.e. mirror latitudes or 
!           latitude extension points).
!           It is also important for bit reproducibility that the order 
!           of points in NADCORE is identical to that when executed
!           on a single processor.

!     Method.
!     -------
!        See documentation

!     Author.
!     ------
!        George Mozdzynski  * ECMWF *
!        Original  : 00-08-01

!     Modifications.
!     -------------
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        G.Mozdzynski (Jan 2011): OOPS cleaning, use of derived type SL_STRUCT
!        T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!        K. Yessad (July 2014): Move some variables.
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : LALLOPR
USE YOMMP0   , ONLY : NPROC, NPRINTLEV
USE YOMSLREP , ONLY : YRSLREP
USE EINT_MOD , ONLY : YRAD, YRSL

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
INTEGER(KIND=JPIM) :: JSL, JAD, JOFF, IOFF, ILAT, IU

LOGICAL :: LLERROR, LLFOUND, LLP, LLDEBUG

INTEGER(KIND=JPIM), ALLOCATABLE :: IADCORE(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: IADLAT(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: ISLBUF(:,:)

INTEGER(KIND=JPIM) :: IMAP(YDGEOMETRY%YRDIM%NDLON)

LOGICAL :: LLUSED(YDGEOMETRY%YRDIM%NDLON)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"

!    -------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUSLAD1',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NDLON=>YDDIM%NDLON, &
 & NGPTOT=>YDGEM%NGPTOT, NLOENG=>YDGEM%NLOENG, &
 & NGPTOTAD=>YRSLREP%NGPTOTAD)
!     ------------------------------------------------------------------

LLDEBUG=.FALSE.

LLP = NPRINTLEV >= 1.OR. LALLOPR
IU = NULOUT

ALLOCATE(IADCORE(YRAD%NASLB1))
ALLOCATE(IADLAT(YRAD%NASLB1))
IADLAT(:)=99999999
IF( NPROC>1 )THEN
  NGPTOTAD=0
  DO JSL=1,SIZE(YRSL%NSLMAP,DIM=2)
    LLFOUND=.FALSE.
    DO JAD=1,SIZE(YRAD%NSLMAP,DIM=2)
      IF( YRSL%NSLMAP(1,JSL) == YRAD%NSLMAP(1,JAD) )THEN
        LLFOUND=.TRUE.
        ILAT=YRSL%NSLMAP(1,JSL)
        IMAP(:)=99999999
        DO JOFF=YRAD%NSLMAP(2,JAD),YRAD%NSLMAP(2,JAD)+YRAD%NSLMAP(3,JAD)-1
          IOFF=MOD(JOFF+NLOENG(ILAT)-1,NLOENG(ILAT))+1
          IMAP(IOFF)=JOFF-YRAD%NSLMAP(2,JAD)+1
        ENDDO
        LLUSED(:)=.FALSE.
        DO JOFF=YRSL%NSLMAP(2,JSL),YRSL%NSLMAP(2,JSL)+YRSL%NSLMAP(3,JSL)-1
          IOFF=MOD(JOFF+NLOENG(ILAT)-1,NLOENG(ILAT))+1
          LLUSED(IOFF)=.TRUE.
        ENDDO
        DO JOFF=1,NLOENG(ILAT)
          IF( LLUSED(JOFF) )THEN
            NGPTOTAD=NGPTOTAD+1
            IF( NGPTOTAD > YRAD%NASLB1 )THEN
              CALL ABOR1('SUSLAD1: INTERNAL ERROR NGPTOTAD > YRAD%NASLB1 ')
            ENDIF
            IF( IMAP(JOFF) > NLOENG(ILAT) )THEN
              CALL ABOR1('SUSLAD1: INTERNAL ERRROR IN BUILDING IADCORE)')
            ENDIF
            IADCORE(NGPTOTAD)=YRAD%NSLMAP(4,JAD)+IMAP(JOFF)
            IADLAT(NGPTOTAD)=ILAT
          ENDIF
        ENDDO
      ENDIF
    ENDDO
    IF( .NOT.LLFOUND )THEN
      CALL ABOR1('SUSLAD1: INTERNAL ERROR DURING SEARCH FOR NADCORE POINTS')
    ENDIF
  ENDDO
ELSE
  NGPTOTAD=NGPTOT
ENDIF

WRITE(NULOUT,'("SUSLAD1: YRAD%NASLB1=",I10," NGPTOTAD=",I10," NGPTOT=",I10)')&
 & YRAD%NASLB1,NGPTOTAD,NGPTOT  

ALLOCATE(YRSLREP%NADCORE(NGPTOTAD))
IF(LLP)WRITE(IU,9) 'NADCORE ',SIZE(YRSLREP%NADCORE),SHAPE(YRSLREP%NADCORE)
IF( NPROC>1 )THEN
  YRSLREP%NADCORE(1:NGPTOTAD)=IADCORE(1:NGPTOTAD)
ELSE
  YRSLREP%NADCORE(1:NGPTOTAD)=YRAD%NSLCORE(1:NGPTOTAD)
ENDIF
IF(ALLOCATED(IADCORE)) DEALLOCATE(IADCORE)

IF( LLDEBUG )THEN
  ! confirm that all points in yrad%nslcore are in nadcore
  DO JAD=1,NGPTOTAD
    WRITE(NULOUT,'("SUSLAD1: JAD=",I10," NADCORE(JAD)=",I10)')&
     & JAD,YRSLREP%NADCORE(JAD)  
  ENDDO
  DO JSL=1,NGPTOT
    WRITE(NULOUT,'("SUSLAD1: JSL=",I10," YRAD%NSLCORE(JSL)=",I10)')&
     & JSL,YRAD%NSLCORE(JSL)  
  ENDDO
  LLERROR=.FALSE.
  DO JSL=1,NGPTOT
    LLFOUND=.FALSE.
    DO JAD=1,NGPTOTAD
      IF( YRAD%NSLCORE(JSL) == YRSLREP%NADCORE(JAD) )THEN
        IF( .NOT.LLFOUND )THEN
          LLFOUND=.TRUE.
        ELSE
          WRITE(NULOUT,'("SUSLAD1: JSL=",I10," YRAD%NSLCORE(JSL)=",I10,&
           & " OCCURS MORE THAN ONCE IN NADCORE")')JSL,YRAD%NSLCORE(JSL)  
          LLERROR=.TRUE.
        ENDIF
      ENDIF
    ENDDO
    IF( .NOT.LLFOUND )THEN
      WRITE(NULOUT,'("SUSLAD1: JSL=",I10," YRAD%NSLCORE(JSL)=",I10,&
       & " DOES NOT OCCUR IN NADCORE")')JSL,YRAD%NSLCORE(JSL)  
      LLERROR=.TRUE.
    ENDIF
  ENDDO
  IF( LLERROR )THEN
    ALLOCATE (ISLBUF(YRAD%NASLB1,3))
    ISLBUF(:,:)=99999999
    DO JAD=1,NGPTOTAD
      ISLBUF(YRSLREP%NADCORE(JAD),1)=JAD
      ISLBUF(YRSLREP%NADCORE(JAD),3)=IADLAT(JAD)
    ENDDO
    DO JSL=1,NGPTOT
      ISLBUF(YRAD%NSLCORE(JSL),2)=JSL
    ENDDO
    DO JOFF=1,YRAD%NASLB1
      WRITE(NULOUT,'("SUSLAD1: LAT=",I4," JOFF=",I10," NADCORE POINT ",I10,&
       & "   YRAD%NSLCORE POINT ",I10)')&
       & ISLBUF(JOFF,3),JOFF,ISLBUF(JOFF,1),ISLBUF(JOFF,2)  
    ENDDO
    IF (ALLOCATED(ISLBUF)) DEALLOCATE(ISLBUF)
    CALL FLUSH(NULOUT)
    CALL ABOR1('SUSLAD1: YRAD%NSLCORE NOT A SUBSET OF NADCORE')
  ENDIF

ENDIF

IF(ALLOCATED(IADLAT)) DEALLOCATE(IADLAT)

IF (NPROC > 1) THEN
  ALLOCATE(YRAD%MASK_SLTOT(YRAD%NASLB1))
  IF(LLP)WRITE(IU,9) 'YRAD%MASK_SLTOT',SIZE(YRAD%MASK_SLTOT),SHAPE(YRAD%MASK_SLTOT)
  YRAD%MASK_SLTOT(:)=0
  ALLOCATE(YRSLREP%LADCORE(YRAD%NASLB1))
  IF(LLP)WRITE(IU,9) 'LADCORE',SIZE(YRSLREP%LADCORE),SHAPE(YRSLREP%LADCORE)
  YRSLREP%LADCORE(:)=.FALSE.
  DO JSL=1,NGPTOTAD
    YRSLREP%LADCORE(YRSLREP%NADCORE(JSL))=.TRUE.
  ENDDO
ENDIF

9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
!    -------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUSLAD1',1,ZHOOK_HANDLE)
END SUBROUTINE SUSLAD1
