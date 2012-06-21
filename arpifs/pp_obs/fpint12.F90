SUBROUTINE FPINT12(KFIELDS,KFLDROW,KGPST,KGPEND,KFPROMA,&
 &KFLDSIZB,KFLDBUF,KFLDOFF,KDER,LDMISS,LDNRST,LDMONO,KBOX,KL0,PW,&
 &LDMASK,PBUF,PROW)

#ifdef DOC

!**** *FPINT12*  - FULL-POS horizontal interpolator.

!     PURPOSE.
!     --------

!        Performs interpolations for each point of a row and for a set 
!        of fields.
!        Numbering of the points (I is the interpolation point):

!                      13      5       6      14 

!                      7       1       2       8
!                                 (I)
!                      9       3       4      10

!                      15     11      12      16 
!        Special case of "missing points" : 
!        should any surrounding point be missing, then the nearest "non-missing"
!        point is chosen instead of any interpolation.
!        Should all surrounding points be missing, then the resulting point is
!        considered to be missing as well(value = 0.)
!        NB : a "missing point" is "found" whenever the product of the surrounding 
!        points is less than 1.e-12 ... So beware of this esoteric option which 
!        is used, actually, only for computing the very non-scientific ICAO jet !


!**   INTERFACE.
!     ----------
!       *CALL* *FPINT12*

!        EXPLICIT ARGUMENTS
!        --------------------

!        INPUT:
!         KFIELDS  : Number of fields to treat
!         KFLDROW  : number of fields in row.
!         KGPST    : first output point in row.
!         KGPEND   : last output point in row.
!         KFPROMA  : length of the output row.
!         KFLDSIZB : dimension of a field in the buffer.
!         KFLDBUF  : number of fields in input buffer
!         KFLDOFF  : offset between two consecutive fields in input buffer
!         KDER     : number of "boxes" for each field (used for
!                    "horizontal derivative" in stretched mode). 
!         LDMISS   : .TRUE. to use the nearest non-missing point if there 
!                    are missing points
!         LDNRST   : .TRUE. to replace interpolations by the search of 
!                    the nearest point
!         LDMONO   : .TRUE. if monotonic interpolations
!         KBOX     : index of the subdomain each point belongs.
!                    Used for for pp. of stretched filtred derivatives.
!         KL0      : indexes of the western points, from north to south :
!                    4 points (n³13, 7, 9, 15)
!         PW       : weights for interpolations.
!         LDMASK   : logical mask : .TRUE. => no computation
!         PBUF     : buffer which contain the fields to interpolate.
!        OUTPUT:
!         PROW     : interpolated fields.

!        IMPLICIT ARGUMENTS
!        --------------------
!          None

!     METHOD.
!     -------
!        Horizontal interpolations : with 12 points.
!        can also be used for buffer transfer if there is no 
!        interpolations to perform.
!        Note that the adress of the input field may depend of the 
!        output point (in the case  field is considered as an 
!        "horizontal derivative".
!        Anyway, the computation is done only if the logical mask is .TRUE.

!     EXTERNALS.
!     ----------
!      None

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        See documentation about FULL-POS.

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-04-08
!        Modified by K. YESSAD (MARCH 1997):
!         - rewriting in a way more consistent with routine LAIDDI,
!           using array KL0, prior to parallelisation.
!         - parallelisation of FULL-POS.
!         - some cleaning. 
!        R. El Khatib 98-02-13 PMIN and PMAX as arrays
!        R. El Khatib 98-09-01 
!           split into FPINT12 and FPCOR12
!           merge with FPHOR12, FPMIMAX and FPAERO
!           loop on fields for FPINT12 ; 
!           prepare for 4 points interpolations/nearest point
!           case no interpolations
!        R. El Khatib 00-04-10 Security checks.
!        R. El Khatib 01-10-03 Fix monotonic interpolations for land-sea dependant fields
!     ------------------------------------------------------------------
#endif

#include "tsmbkind.h"

USE YOMSC2   , ONLY : NFPWIDE

IMPLICIT NONE


!     LOCAL INTEGER PARAMETERS

INTEGER_M, INTENT(IN) :: KFIELDS, KFLDROW, KFLDSIZB
INTEGER_M, INTENT(IN) :: KGPST, KGPEND, KFPROMA, KDER(KFIELDS)
INTEGER_M, INTENT(IN) :: KFLDBUF, KFLDOFF, KBOX(KFPROMA)
INTEGER_M, INTENT(IN) :: KL0(KFPROMA,NFPWIDE+1)
LOGICAL,   INTENT(IN) :: LDMISS(KFIELDS), LDMASK(KFIELDS)
LOGICAL,   INTENT(IN) :: LDNRST(KFIELDS), LDMONO(KFIELDS)
REAL_B,    INTENT(IN) :: PW(KFPROMA,4*NFPWIDE), PBUF(KFLDSIZB*KFLDBUF)

REAL_B,    INTENT(OUT) :: PROW(KFPROMA,KFLDROW)

!     IADD : field index in input buffer.
!     ZBUF : local copy of surrounding points
!     ZPROD: product of the surrounding points
!     INRST: location in input buffer of the points with highest weight 

INTEGER_M :: IADD(KFPROMA), INRST(KFPROMA,2)
INTEGER_M :: IMAX(1), IADDFLD(KFIELDS), IMAX0(KFPROMA,2)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IDER, JF, JI, JW, IPW

!     LOCAL REAL SCALARS
REAL_B :: ZEPS, ZMAX(KFPROMA), ZMIN(KFPROMA)
REAL_B, ALLOCATABLE :: ZBUF(:,:), ZPROD(:)

!     ------------------------------------------------------------------

!*    0. CHECK DIMENSIONS
!        ----------------

IF (NFPWIDE == 3) THEN
  IPW=12
ELSE
  CALL ABOR1('FPINT12 : ERROR NFPWIDE')
ENDIF

!*    1. SET FIELDS ADRESSES IN INPUT BUFFER
!        -----------------------------------

IADDFLD(1)=0
DO JF = 2, KFIELDS
  IADDFLD(JF)=IADDFLD(JF-1) + KDER(JF-1)
ENDDO
IF (KFLDBUF < IADDFLD(KFIELDS)+KDER(KFIELDS)) THEN
  CALL ABOR1('FPINT12 : INTERNAL ERROR IADDFLD')
ENDIF

!*    2. FIND NEAREST POINT AND A LAND-SEA COMPATIBLE POINT TO START
!       ------------------------------------------------------------

ZEPS=EPSILON(_ONE_)*10._JPRB

IF (ANY(LDNRST).OR.ANY(LDMONO)) THEN
! Search the nearest land-sea compatible point
  DO JI=KGPST,KGPEND
    IMAX0(JI,1:1)=MAXLOC(PW(JI,1:IPW))
  ENDDO
! Search a land-sea compatible point among the 4 nearest ones first, then among all
  IMAX0(:,2)=0
  DO JW=1,12
    DO JI=KGPST,KGPEND
      IF (PW(JI,JW) >= ZEPS .AND. IMAX0(JI,2) == 0) IMAX0(JI,2)=JW
    ENDDO
  ENDDO
  DO JW=1,2
    DO JI=KGPST,KGPEND
      IF (IMAX0(JI,JW) == 1) INRST(JI,JW)=KL0(JI,2)+1
      IF (IMAX0(JI,JW) == 2) INRST(JI,JW)=KL0(JI,2)+2
      IF (IMAX0(JI,JW) == 3) INRST(JI,JW)=KL0(JI,3)+1
      IF (IMAX0(JI,JW) == 4) INRST(JI,JW)=KL0(JI,3)+2
      IF (IMAX0(JI,JW) == 5) INRST(JI,JW)=KL0(JI,1)+1
      IF (IMAX0(JI,JW) == 6) INRST(JI,JW)=KL0(JI,1)+2
      IF (IMAX0(JI,JW) == 7) INRST(JI,JW)=KL0(JI,2)
      IF (IMAX0(JI,JW) == 8) INRST(JI,JW)=KL0(JI,2)+3
      IF (IMAX0(JI,JW) == 9) INRST(JI,JW)=KL0(JI,3)
      IF (IMAX0(JI,JW) == 10) INRST(JI,JW)=KL0(JI,3)+3
      IF (IMAX0(JI,JW) == 11) INRST(JI,JW)=KL0(JI,4)+1
      IF (IMAX0(JI,JW) == 12) INRST(JI,JW)=KL0(JI,4)+2
    ENDDO
  ENDDO
ENDIF


!*    3. LOOP ON ALL FIELDS
!        ------------------

DO JF = 1, KFIELDS

!*      3.1 SKIP THE FIELD IF THE LOGICAL MASK IS .FALSE.

  IF (LDMASK(JF)) THEN
    CYCLE
  ENDIF

!*      3.2 COMPUTE INPUT FIELD ADRESS

!       IDER=0, or 1 if derivative
  IDER=MIN(KDER(JF)-1,1)
  DO JI=KGPST,KGPEND
    IADD(JI)=KFLDOFF*(IADDFLD(JF)+(KBOX(JI)-1)*IDER)
  ENDDO

!*      3.3 COMPUTE OUTPUT POINT

  IF (.NOT.LDNRST(JF)) THEN
    DO JI=KGPST,KGPEND
      PROW(JI,JF)=( PW(JI, 1)*PBUF(IADD(JI)+KL0(JI,2)+1)&
       &+ PW(JI, 2)*PBUF(IADD(JI)+KL0(JI,2)+2)&
       &+ PW(JI, 3)*PBUF(IADD(JI)+KL0(JI,3)+1)&
       &+ PW(JI, 4)*PBUF(IADD(JI)+KL0(JI,3)+2)&
       &+ PW(JI, 5)*PBUF(IADD(JI)+KL0(JI,1)+1)&
       &+ PW(JI, 6)*PBUF(IADD(JI)+KL0(JI,1)+2)&
       &+ PW(JI, 7)*PBUF(IADD(JI)+KL0(JI,2)  )&
       &+ PW(JI, 8)*PBUF(IADD(JI)+KL0(JI,2)+3)&
       &+ PW(JI, 9)*PBUF(IADD(JI)+KL0(JI,3)  )&
       &+ PW(JI,10)*PBUF(IADD(JI)+KL0(JI,3)+3)&
       &+ PW(JI,11)*PBUF(IADD(JI)+KL0(JI,4)+1)&
       &+ PW(JI,12)*PBUF(IADD(JI)+KL0(JI,4)+2) )
    ENDDO
    IF (LDMONO(JF)) THEN
      DO JI=KGPST,KGPEND
        ZMAX(JI)=PBUF(IADD(JI)+INRST(JI,2))
        ZMIN(JI)=PBUF(IADD(JI)+INRST(JI,2))
        IF (PW(JI, 1) >= ZEPS) ZMAX(JI)=MAX(ZMAX(JI),PBUF(IADD(JI)+KL0(JI,2)+1))
        IF (PW(JI, 2) >= ZEPS) ZMAX(JI)=MAX(ZMAX(JI),PBUF(IADD(JI)+KL0(JI,2)+2))
        IF (PW(JI, 3) >= ZEPS) ZMAX(JI)=MAX(ZMAX(JI),PBUF(IADD(JI)+KL0(JI,3)+1))
        IF (PW(JI, 4) >= ZEPS) ZMAX(JI)=MAX(ZMAX(JI),PBUF(IADD(JI)+KL0(JI,3)+2))
        IF (PW(JI, 1) >= ZEPS) ZMIN(JI)=MIN(ZMIN(JI),PBUF(IADD(JI)+KL0(JI,2)+1))
        IF (PW(JI, 2) >= ZEPS) ZMIN(JI)=MIN(ZMIN(JI),PBUF(IADD(JI)+KL0(JI,2)+2))
        IF (PW(JI, 3) >= ZEPS) ZMIN(JI)=MIN(ZMIN(JI),PBUF(IADD(JI)+KL0(JI,3)+1))
        IF (PW(JI, 4) >= ZEPS) ZMIN(JI)=MIN(ZMIN(JI),PBUF(IADD(JI)+KL0(JI,3)+2))
        IF (IMAX0(JI,2) > 4) THEN
          IF (PW(JI, 5) >= ZEPS) ZMAX(JI)=MAX(ZMAX(JI),PBUF(IADD(JI)+KL0(JI,1)+1))
          IF (PW(JI, 6) >= ZEPS) ZMAX(JI)=MAX(ZMAX(JI),PBUF(IADD(JI)+KL0(JI,1)+2))
          IF (PW(JI, 7) >= ZEPS) ZMAX(JI)=MAX(ZMAX(JI),PBUF(IADD(JI)+KL0(JI,2)  ))
          IF (PW(JI, 8) >= ZEPS) ZMAX(JI)=MAX(ZMAX(JI),PBUF(IADD(JI)+KL0(JI,2)+3))
          IF (PW(JI, 9) >= ZEPS) ZMAX(JI)=MAX(ZMAX(JI),PBUF(IADD(JI)+KL0(JI,3)  ))
          IF (PW(JI,10) >= ZEPS) ZMAX(JI)=MAX(ZMAX(JI),PBUF(IADD(JI)+KL0(JI,3)+3))
          IF (PW(JI,11) >= ZEPS) ZMAX(JI)=MAX(ZMAX(JI),PBUF(IADD(JI)+KL0(JI,4)+1))
          IF (PW(JI,12) >= ZEPS) ZMAX(JI)=MAX(ZMAX(JI),PBUF(IADD(JI)+KL0(JI,4)+2))
          IF (PW(JI, 5) >= ZEPS) ZMIN(JI)=MIN(ZMIN(JI),PBUF(IADD(JI)+KL0(JI,1)+1))
          IF (PW(JI, 6) >= ZEPS) ZMIN(JI)=MIN(ZMIN(JI),PBUF(IADD(JI)+KL0(JI,1)+2))
          IF (PW(JI, 7) >= ZEPS) ZMIN(JI)=MIN(ZMIN(JI),PBUF(IADD(JI)+KL0(JI,2)  ))
          IF (PW(JI, 8) >= ZEPS) ZMIN(JI)=MIN(ZMIN(JI),PBUF(IADD(JI)+KL0(JI,2)+3))
          IF (PW(JI, 9) >= ZEPS) ZMIN(JI)=MIN(ZMIN(JI),PBUF(IADD(JI)+KL0(JI,3)  ))
          IF (PW(JI,10) >= ZEPS) ZMIN(JI)=MIN(ZMIN(JI),PBUF(IADD(JI)+KL0(JI,3)+3))
          IF (PW(JI,11) >= ZEPS) ZMIN(JI)=MIN(ZMIN(JI),PBUF(IADD(JI)+KL0(JI,4)+1))
          IF (PW(JI,12) >= ZEPS) ZMIN(JI)=MIN(ZMIN(JI),PBUF(IADD(JI)+KL0(JI,4)+2))
        ENDIF
        PROW(JI,JF) = MIN(ZMAX(JI),MAX(ZMIN(JI),PROW(JI,JF)))
      ENDDO
    ENDIF
    IF (LDMISS(JF)) THEN
      ALLOCATE(ZBUF(KFPROMA,IPW))
      DO JI=KGPST,KGPEND
        ZBUF(JI, 1)=PBUF(IADD(JI)+KL0(JI,2)+1)
        ZBUF(JI, 2)=PBUF(IADD(JI)+KL0(JI,2)+2)
        ZBUF(JI, 3)=PBUF(IADD(JI)+KL0(JI,3)+1)
        ZBUF(JI, 4)=PBUF(IADD(JI)+KL0(JI,3)+2)
        ZBUF(JI, 5)=PBUF(IADD(JI)+KL0(JI,1)+1)
        ZBUF(JI, 6)=PBUF(IADD(JI)+KL0(JI,1)+2)
        ZBUF(JI, 7)=PBUF(IADD(JI)+KL0(JI,2)  )
        ZBUF(JI, 8)=PBUF(IADD(JI)+KL0(JI,2)+3)
        ZBUF(JI, 9)=PBUF(IADD(JI)+KL0(JI,3)  )
        ZBUF(JI,10)=PBUF(IADD(JI)+KL0(JI,3)+3)
        ZBUF(JI,11)=PBUF(IADD(JI)+KL0(JI,4)+1)
        ZBUF(JI,12)=PBUF(IADD(JI)+KL0(JI,4)+2)
      ENDDO
      ALLOCATE(ZPROD(KFPROMA))
      ZPROD(:)=_ONE_
      DO JW=1,IPW
        ZPROD(KGPST:KGPEND)=ZPROD(KGPST:KGPEND)*ZBUF(KGPST:KGPEND,JW)
      ENDDO
      DO JI=KGPST,KGPEND
        IF (ZPROD(JI) < ZEPS) THEN
          IMAX=MAXLOC(PW(JI,1:IPW))
          PROW(JI,JF) = ZBUF(JI,IMAX(1))
        ENDIF
      ENDDO
      DEALLOCATE(ZBUF)
      DEALLOCATE(ZPROD)
    ENDIF
  ELSE
    DO JI=KGPST,KGPEND
      PROW(JI,JF) = PBUF(IADD(JI)+INRST(JI,1))
    ENDDO
  ENDIF

ENDDO
!     ------------------------------------------------------------------

RETURN
END SUBROUTINE FPINT12
