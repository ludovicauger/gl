SUBROUTINE HORIZ_AVG(YDGEOMETRY,PGP,PSUM)
!-----------------------------------------------------------------------
!*** *HORIZ_AVG* ***
!
!   Purpose:
!   --------
!      Horizontal average
! 
!   Interface:
!   ----------
!      CALL HORIZ_AVG(YDGEOMETRY,PGP,PSUM)
! 
!   Explicit arguments: 
!   --------------------  
!      YDGEOMETRY : geometry type   
!      PGP :  grid-point horizontal field         
!      PSUM : horizontal average
!
!   Reference:
!   ----------
!
!   Author:
!   -------
!      Benjamin Ménétrier and Yann Michel
! 
!   Modifications:
!   --------------
!      Original   15-04-17
!      Modified   2015-05-21   Y. Michel: use of YRGSGEOM_NB%GAW to avg
!-----------------------------------------------------------------------
USE PARKIND1,   ONLY : JPIM,JPRB
USE YOMHOOK,    ONLY : LHOOK, DR_HOOK
USE YOMMP0,     ONLY : MYPROC, NPROC
USE MPL_MODULE, ONLY : MPL_SEND,MPL_RECV,MPL_BARRIER
USE GEOMETRY_MOD, ONLY : GEOMETRY
!-----------------------------------------------------------------------
IMPLICIT NONE
!-----------------------------------------------------------------------
TYPE(GEOMETRY),INTENT(IN)     :: YDGEOMETRY
REAL(KIND=JPRB),INTENT(IN)    :: PGP(1:YDGEOMETRY%YRGEM%NGPTOT)
REAL(KIND=JPRB),INTENT(OUT)   :: PSUM
!-----------------------------------------------------------------------
INTEGER(KIND=JPIM),PARAMETER :: IOMASTER=1
INTEGER(KIND=JPIM) :: IGPTOT, IPROC, ITAG
REAL(KIND=JPRB) :: ZAVG(NPROC)
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('HORIZ_AVG',0,ZHOOK_HANDLE)
ASSOCIATE(YDGEM=>YDGEOMETRY%YRGEM)
!-----------------------------------------------------------------------
ITAG=4321
PSUM=0.0_JPRB

!* Accumulation
ZAVG(MYPROC)=0.0_JPRB
DO IGPTOT=1,YDGEM%NGPTOT
   ZAVG(MYPROC)=ZAVG(MYPROC)+PGP(IGPTOT)*YDGEOMETRY%YRGSGEOM_NB%GAW(IGPTOT)
   !ZAVG(MYPROC)=ZAVG(MYPROC)+PGP(IGPTOT)/REAL(YRGEM%NGPTOT,JPRB)
ENDDO

!* Gather results on IOMASTER
IF (NPROC>1) THEN
  !* Send to IOMASTER
  IF (MYPROC/=IOMASTER)THEN
    CALL MPL_SEND(ZAVG(MYPROC),KDEST=IOMASTER,KTAG=ITAG,CDSTRING='HORIZ_AVG:')
  ENDIF
  !* Receive in IOMASTER
  IF (MYPROC==IOMASTER) THEN
    DO IPROC=1,NPROC
      IF (IPROC/=IOMASTER) THEN
        CALL MPL_RECV(ZAVG(IPROC),KSOURCE=IPROC,KTAG=ITAG,CDSTRING='HORIZ_AVG:')
      ENDIF
    ENDDO
  ENDIF
  CALL MPL_BARRIER(CDSTRING='HORIZ_AVG:')
  ITAG=ITAG+1
ENDIF
IF(MYPROC==IOMASTER) THEN
  PSUM=SUM(ZAVG)
ENDIF

!* Broadcast RESULT from IOMASTER
IF (NPROC>1) THEN
  !* Send value from IOMASTER
  IF (MYPROC==IOMASTER) THEN
    DO IPROC=1,NPROC
      IF (IPROC/=IOMASTER) THEN
        CALL MPL_SEND(PSUM,KDEST=IPROC,KTAG=ITAG,CDSTRING='HORIZ_AVG:')
      ENDIF
    ENDDO
  ENDIF
  !* Receive from IOMASTER
  IF (MYPROC/=IOMASTER) THEN
    CALL MPL_RECV(PSUM,KSOURCE=IOMASTER,KTAG=ITAG,CDSTRING='HORIZ_AVG:')
  ENDIF
  CALL MPL_BARRIER(CDSTRING='HORIZ_AVG:')
  ITAG=ITAG+1
ENDIF

!-----------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('HORIZ_AVG',1,ZHOOK_HANDLE)
!-----------------------------------------------------------------------
END SUBROUTINE HORIZ_AVG
