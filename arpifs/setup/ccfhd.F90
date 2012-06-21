SUBROUTINE CCFHD(KPN,KPP,KLATMX,KLEV,PBD,PCD,PFAL)

#ifdef DOC

!**** *CCFHD* - Calculate Coefficients for Fourier space Horizontal Diffusion

!     Purpose.
!     --------
!           Calculate Coefficients for Fourier space Horizontal Diffusion 

!**   Interface.
!     ----------
!       *CALL* *CCFHD(...)

!        Explicit arguments :  
!        --------------------
!         INPUT:
!          KPN        - first latitude of computations
!          KPP        - last latitude of computations
!          KLATMX     - latitudinal dimension of array
!          KLEV       - vertical dimension
!          PBD        - diagonal 2x2 matrix coefficients
!          PCD        - overdiagonal 2x2 matrix coefficients
!         INPUT/OUTPUT:
!          PFAL       - coefficients for matrix inversion

!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------
!       See documentation

!     Externals.
!     ----------
!      none.
!      Called by SUFGPHD

!     Author.
!     -------
!        M. TOLSTYKH

!     Modifications.
!     --------------
!        Original  : Nov 1997 
!        M. TOLSTYKH (December 2000):  Vert. dependency for Fourier diffusion

! -----------------------------------------------------------------------

#endif


#include "tsmbkind.h"

IMPLICIT NONE


INTEGER_M,INTENT(IN)  :: KPN, KPP, KLATMX, KLEV
REAL_B,INTENT(IN)     :: PBD(5,KLEV,0:KLATMX),PCD(5,KLEV,0:KLATMX)
REAL_B,INTENT(INOUT)  :: PFAL(9,KLEV,0:KLATMX)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IJEN, IJST, J, JJ, JK, JL

!     LOCAL REAL SCALARS
REAL_B :: ZDET, ZW11, ZW12, ZW21, ZW22


IJST = KPN + 1
IJEN = KPP - 1

DO JL = 1, KLEV
  ZDET = _ONE_/(PBD(1,JL,KPN)*PBD(4,JL,KPN)-PBD(2,JL,KPN)*PBD(3,JL,KPN))
  PFAL(1,JL,KPN) = - (PBD(4,JL,KPN)*PCD(1,JL,KPN) &
               &- PBD(2,JL,KPN)*PCD(3,JL,KPN)) * ZDET
  PFAL(2,JL,KPN) = - (PBD(4,JL,KPN)*PCD(2,JL,KPN) &
               &- PBD(2,JL,KPN)*PCD(4,JL,KPN)) * ZDET
  PFAL(3,JL,KPN) = (PBD(3,JL,KPN)*PCD(1,JL,KPN) &
               &- PBD(1,JL,KPN)*PCD(3,JL,KPN)) * ZDET
  PFAL(4,JL,KPN) = (PBD(3,JL,KPN)*PCD(2,JL,KPN) &
               &- PBD(1,JL,KPN)*PCD(4,JL,KPN)) * ZDET

  DO  J = IJST, IJEN
    ZW11 = PFAL(5,JL,J)*PFAL(1,JL,J-1) + PBD(1,JL,J)
    ZW12 = PFAL(5,JL,J)*PFAL(2,JL,J-1) + PBD(2,JL,J)
    ZW21 = PFAL(5,JL,J)*PFAL(3,JL,J-1) + PBD(3,JL,J)
    ZW22 = PFAL(5,JL,J)*PFAL(4,JL,J-1) + PBD(4,JL,J)
    ZDET = _ONE_/(ZW11*ZW22-ZW12*ZW21)
    PFAL(6,JL,J) = ZW11*ZDET
    PFAL(7,JL,J) = ZW12*ZDET
    PFAL(8,JL,J) = ZW21*ZDET
    PFAL(9,JL,J) = ZW22*ZDET
    PFAL(1,JL,J)=-PFAL(9,JL,J)*PCD(1,JL,J)+PFAL(7,JL,J)*PCD(3,JL,J)
    PFAL(2,JL,J)=-PFAL(9,JL,J)*PCD(2,JL,J)+PFAL(7,JL,J)*PCD(4,JL,J)
    PFAL(3,JL,J) =PFAL(8,JL,J)*PCD(1,JL,J)-PFAL(6,JL,J)*PCD(3,JL,J)
    PFAL(4,JL,J) =PFAL(8,JL,J)*PCD(2,JL,J)-PFAL(6,JL,J)*PCD(4,JL,J)
  ENDDO
  ZW11 = PFAL(5,JL,KPP)*PFAL(1,JL,IJEN) + PBD(1,JL,KPP)
  ZW12 = PFAL(5,JL,KPP)*PFAL(2,JL,IJEN) + PBD(2,JL,KPP)
  ZW21 = PFAL(5,JL,KPP)*PFAL(3,JL,IJEN) + PBD(3,JL,KPP)
  ZW22 = PFAL(5,JL,KPP)*PFAL(4,JL,IJEN) + PBD(4,JL,KPP)
  ZDET = _ONE_/(ZW11*ZW22-ZW12*ZW21)
  PFAL(6,JL,KPP) = ZW11*ZDET
  PFAL(7,JL,KPP) = ZW12*ZDET
  PFAL(8,JL,KPP) = ZW21*ZDET
  PFAL(9,JL,KPP) = ZW22*ZDET
ENDDO

IF (KPN /= 0) THEN
  DO JJ = KPN, KPP
    DO JL = 1, KLEV
      DO JK = 1, 9
        PFAL(JK,JL,JJ-KPN) = PFAL(JK,JL,JJ)
      ENDDO
    ENDDO
  ENDDO
ENDIF

! ------------------------------------------------------------

RETURN
END SUBROUTINE CCFHD
