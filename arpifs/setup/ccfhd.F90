SUBROUTINE CCFHD(KPN,KPP,KLATMX,KLEV,PBD,PCD,PFAA,PFAL)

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
!          PFAA        - subdiagonal matrix coefficient
!         OUTPUT:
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
!        M. TOLSTYKH (02/2002): Some optimizations
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

! -----------------------------------------------------------------------

#endif

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KLATMX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPP 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PBD(5,KLEV,0:KLATMX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCD(5,KLEV,0:KLATMX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFAA(0:KLATMX) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFAL(KLEV,8,0:KLATMX) 
INTEGER(KIND=JPIM) :: IJEN, IJST, J, JJ, JK, JL

REAL(KIND=JPRB) :: ZDET, ZW11, ZW12, ZW21, ZW22
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('CCFHD',0,ZHOOK_HANDLE)
IJST = KPN + 1
IJEN = KPP - 1

DO JL = 1, KLEV
  ZDET = 1.0_JPRB/(PBD(1,JL,KPN)*PBD(4,JL,KPN)-PBD(2,JL,KPN)*PBD(3,JL,KPN))
  PFAL(JL,1,KPN) = - (PBD(4,JL,KPN)*PCD(1,JL,KPN) &
   & - PBD(2,JL,KPN)*PCD(3,JL,KPN)) * ZDET  
  PFAL(JL,2,KPN) = - (PBD(4,JL,KPN)*PCD(2,JL,KPN) &
   & - PBD(2,JL,KPN)*PCD(4,JL,KPN)) * ZDET  
  PFAL(JL,3,KPN) = (PBD(3,JL,KPN)*PCD(1,JL,KPN) &
   & - PBD(1,JL,KPN)*PCD(3,JL,KPN)) * ZDET  
  PFAL(JL,4,KPN) = (PBD(3,JL,KPN)*PCD(2,JL,KPN) &
   & - PBD(1,JL,KPN)*PCD(4,JL,KPN)) * ZDET  

  DO  J = IJST, IJEN
    ZW11 = PFAA(J)*PFAL(JL,1,J-1) + PBD(1,JL,J)
    ZW12 = PFAA(J)*PFAL(JL,2,J-1) + PBD(2,JL,J)
    ZW21 = PFAA(J)*PFAL(JL,3,J-1) + PBD(3,JL,J)
    ZW22 = PFAA(J)*PFAL(JL,4,J-1) + PBD(4,JL,J)
    ZDET = 1.0_JPRB/(ZW11*ZW22-ZW12*ZW21)
    PFAL(JL,5,J) = ZW11*ZDET
    PFAL(JL,6,J) = ZW12*ZDET
    PFAL(JL,7,J) = ZW21*ZDET
    PFAL(JL,8,J) = ZW22*ZDET
    PFAL(JL,1,J)=-PFAL(JL,8,J)*PCD(1,JL,J)+PFAL(JL,6,J)*PCD(3,JL,J)
    PFAL(JL,2,J)=-PFAL(JL,8,J)*PCD(2,JL,J)+PFAL(JL,6,J)*PCD(4,JL,J)
    PFAL(JL,3,J) =PFAL(JL,7,J)*PCD(1,JL,J)-PFAL(JL,5,J)*PCD(3,JL,J)
    PFAL(JL,4,J) =PFAL(JL,7,J)*PCD(2,JL,J)-PFAL(JL,5,J)*PCD(4,JL,J)
  ENDDO
  ZW11 = PFAA(KPP)*PFAL(JL,1,IJEN) + PBD(1,JL,KPP)
  ZW12 = PFAA(KPP)*PFAL(JL,2,IJEN) + PBD(2,JL,KPP)
  ZW21 = PFAA(KPP)*PFAL(JL,3,IJEN) + PBD(3,JL,KPP)
  ZW22 = PFAA(KPP)*PFAL(JL,4,IJEN) + PBD(4,JL,KPP)
  ZDET = 1.0_JPRB/(ZW11*ZW22-ZW12*ZW21)
  PFAL(JL,5,KPP) = ZW11*ZDET
  PFAL(JL,6,KPP) = ZW12*ZDET
  PFAL(JL,7,KPP) = ZW21*ZDET
  PFAL(JL,8,KPP) = ZW22*ZDET
ENDDO

IF (KPN /= 0) THEN
  DO JJ = KPN, KPP
    DO JK = 1, 8
      DO JL = 1, KLEV
        PFAL(JL,JK,JJ-KPN) = PFAL(JL,JK,JJ)
      ENDDO
    ENDDO
  ENDDO
ENDIF

! ------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CCFHD',1,ZHOOK_HANDLE)
END SUBROUTINE CCFHD
