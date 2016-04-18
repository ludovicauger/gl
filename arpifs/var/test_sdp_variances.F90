SUBROUTINE TEST_SDP_VARIANCES(YDGEOMETRY,K3D,K2D,KGRB3,KGRB2,PGP3,PGP2)
!-----------------------------------------------------------------------
!*** *TEST_SDP_VARIANCES* ***
!
!   Purpose.
!   --------
!   Test for positivity of variance fields
!
!   Interface.
!   ----------
!      CALL TEST_SDP_VARIANCES(YDGEOMETRY,K3D,K2D,KGRB3,KGRB2,PGP3,PGP2)
! 
!   Explicit arguments : 
!   --------------------   
!      YDGEOMETRY : geometry type  
!      K3D : number of 3D variables
!      K2D : number of 2D variables
!      KGRB3 : 3D GRIB indices
!      KGRB2 : 2D GRIB indices         
!      PGP3 : 3D variance in grid-point space
!      PGP2 : 2D variance in grid-point space
!
!   Reference.
!   ----------
!      Legrand and Michel, Tellus A, 2014
!
!   Author.
!   -------
!      Yann Michel
!
!   Modifications.
!   --------------
!      Original   2015-07-03
!-----------------------------------------------------------------------
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMMP0,   ONLY : MYPROC, NPROC
USE YOMLUN,   ONLY : NULOUT   
USE DIWRGRID_MOD, ONLY : DIWRGRID_SEND, DIWRGRID_RECV
USE MPL_MODULE, ONLY: MPL_BARRIER
USE GEOMETRY_MOD, ONLY : GEOMETRY
!-----------------------------------------------------------------------
IMPLICIT NONE
!-----------------------------------------------------------------------
TYPE(GEOMETRY),INTENT(INOUT) :: YDGEOMETRY
INTEGER(KIND=JPIM),INTENT(IN) :: K3D
INTEGER(KIND=JPIM),INTENT(IN) :: K2D
INTEGER(KIND=JPIM),INTENT(IN) :: KGRB3(K3D)
INTEGER(KIND=JPIM),INTENT(IN) :: KGRB2(K2D)
REAL(KIND=JPRB)   , INTENT(IN) :: PGP3(:,:,:,:)
REAL(KIND=JPRB)   , INTENT(IN) :: PGP2(:,:,:)
!-----------------------------------------------------------------------
INTEGER(KIND=JPIM), PARAMETER :: IOMASTER=1
INTEGER(KIND=JPIM) :: IVAR, ILEV
INTEGER(KIND=JPIM) :: JKGLO,ISTC,IENDC,IBL,JROF,ITAG
REAL(KIND=JPRB), ALLOCATABLE :: ZGG(:,:), ZGGTOT(:,:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('TEST_SDP_VARIANCES',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM)
ASSOCIATE(NFLEVG=>YDDIMV%NFLEVG, NGPTOTG=>YDGEM%NGPTOTG, &
 & NGPTOT=>YDGEM%NGPTOT, NPROMA=>YDDIM%NPROMA)
!-----------------------------------------------------------------------
!* Allocate
ALLOCATE(ZGG(NGPTOT,NFLEVG))
ALLOCATE(ZGGTOT(NGPTOTG,NFLEVG))
ITAG=4321

!* 3D variables
DO IVAR=1,K3D
   WRITE (NULOUT,*) 'TEST_SDP_VARIANCES, 3D field #',IVAR,' : ',KGRB3(IVAR)
   !* Format data
   DO JKGLO=1,NGPTOT,NPROMA
      ISTC=1
      IENDC=MIN(NPROMA,NGPTOT-JKGLO+1)
      IBL=(JKGLO-1)/NPROMA+1
      DO JROF=ISTC,IENDC
         DO ILEV=1,NFLEVG
            ZGG(JKGLO-1+JROF,ILEV) = PGP3(JROF,ILEV,IVAR,IBL)
         ENDDO
      ENDDO
   ENDDO
   !* Gather grid on IOMASTER
   IF (NPROC > 1) THEN
      !* Send field to IOMASTER
      IF (MYPROC/=IOMASTER) THEN
         CALL DIWRGRID_SEND(YDGEM,IOMASTER,NFLEVG,ZGG,ITAG)  
      ENDIF
      !* Receive in IOMASTER
      IF (MYPROC==IOMASTER) THEN
         CALL DIWRGRID_RECV(YDGEOMETRY,NFLEVG,ZGG,ITAG,ZGGTOT)
      ENDIF
      CALL MPL_BARRIER(CDSTRING='TEST_SDP_VARIANCES')
   ELSE
      ZGGTOT=ZGG
   ENDIF
   !* Diagnose how many gridpoints are <0
   WRITE (NULOUT,*) 'TEST_SDP_VARIANCES:: NUMBER OF GP WITH NEG. VALUES ',COUNT(ZGGTOT<0)
   WRITE (NULOUT,*) 'TEST_SDP_VARIANCES:: IN PROPORTION ',&
        & REAL(COUNT(ZGGTOT<0),JPRB)/REAL(NFLEVG*NGPTOTG,JPRB)
   ITAG=ITAG+1
ENDDO

!* Deallocate
DEALLOCATE(ZGG)
DEALLOCATE(ZGGTOT)
!-----------------------------------------------------------------------
!* Allocate
ALLOCATE(ZGG(NGPTOT,1))
ALLOCATE(ZGGTOT(NGPTOTG,1))

!* 2D variables
DO IVAR=1,K2D
   WRITE (NULOUT,*) 'TEST_SDP_VARIANCES, 2D field #',IVAR,' : ',KGRB2(IVAR)
   !* Format data
   DO JKGLO=1,NGPTOT,NPROMA
      ISTC=1
      IENDC=MIN(NPROMA,NGPTOT-JKGLO+1)
      IBL=(JKGLO-1)/NPROMA+1
      DO JROF=ISTC,IENDC
         ZGG(JKGLO-1+JROF,1) = PGP2(JROF,IVAR,IBL)
      ENDDO
   ENDDO
   !* Gather grid on IOMASTER
   IF (NPROC > 1) THEN
      !* Send field to IOMASTER
      IF (MYPROC/=IOMASTER) THEN
         CALL DIWRGRID_SEND(YDGEM,IOMASTER,1,ZGG,ITAG)  
      ENDIF
      !* Receive in IOMASTER
      IF (MYPROC==IOMASTER) THEN
         CALL DIWRGRID_RECV(YDGEOMETRY,1,ZGG,ITAG,ZGGTOT)
      ENDIF
      CALL MPL_BARRIER(CDSTRING='TEST_SDP_VARIANCES')
   ELSE
      ZGGTOT=ZGG
   ENDIF
   !* Diagnose how many gridpoints are <0
   WRITE (NULOUT,*) 'TEST_SDP_VARIANCES:: NUMBER OF GP WITH NEG. VALUES ',COUNT(ZGGTOT<0)
   WRITE (NULOUT,*) 'TEST_SDP_VARIANCES:: IN PROPORTION ',&
        & REAL(COUNT(ZGGTOT<0),JPRB)/REAL(NGPTOTG,JPRB)
   ITAG=ITAG+1
ENDDO

!* Deallocate
DEALLOCATE(ZGG)
DEALLOCATE(ZGGTOT)

!-----------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('TEST_SDP_VARIANCES',1,ZHOOK_HANDLE)
!-----------------------------------------------------------------------
END SUBROUTINE TEST_SDP_VARIANCES
!-----------------------------------------------------------------------
