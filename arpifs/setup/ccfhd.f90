      SUBROUTINE CCFHD(KPN,KPP,KLATMX,PBD,PCD,PFAL)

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

! -----------------------------------------------------------------------

#endif

      IMPLICIT LOGICAL (L)

      INTEGER,INTENT(IN)  :: KPN, KPP, KLATMX
      REAL,INTENT(IN)     :: PBD(5,0:KLATMX),PCD(5,0:KLATMX)
      REAL,INTENT(INOUT)  :: PFAL(9,0:KLATMX)
!
      IJST = KPN + 1
      IJEN = KPP - 1

      ZDET = 1.0/(PBD(1,KPN)*PBD(4,KPN)-PBD(2,KPN)*PBD(3,KPN))
      PFAL(1,KPN) = - (PBD(4,KPN)*PCD(1,KPN)
     &                    - PBD(2,KPN)*PCD(3,KPN)) * ZDET
      PFAL(2,KPN) = - (PBD(4,KPN)*PCD(2,KPN)
     &                    - PBD(2,KPN)*PCD(4,KPN)) * ZDET
      PFAL(3,KPN) = (PBD(3,KPN)*PCD(1,KPN)
     &                    - PBD(1,KPN)*PCD(3,KPN)) * ZDET
      PFAL(4,KPN) = (PBD(3,KPN)*PCD(2,KPN)
     &                    - PBD(1,KPN)*PCD(4,KPN)) * ZDET

      DO  J = IJST, IJEN
        ZW11 = PFAL(5,J)*PFAL(1,J-1) + PBD(1,J)
        ZW12 = PFAL(5,J)*PFAL(2,J-1) + PBD(2,J)
        ZW21 = PFAL(5,J)*PFAL(3,J-1) + PBD(3,J)
        ZW22 = PFAL(5,J)*PFAL(4,J-1) + PBD(4,J)
        ZDET = 1.0/(ZW11*ZW22-ZW12*ZW21)
        PFAL(6,J) = ZW11*ZDET
        PFAL(7,J) = ZW12*ZDET
        PFAL(8,J) = ZW21*ZDET
        PFAL(9,J) = ZW22*ZDET
        PFAL(1,J)=-PFAL(9,J)*PCD(1,J)+PFAL(7,J)*PCD(3,J)
        PFAL(2,J)=-PFAL(9,J)*PCD(2,J)+PFAL(7,J)*PCD(4,J)
        PFAL(3,J) =PFAL(8,J)*PCD(1,J)-PFAL(6,J)*PCD(3,J)
        PFAL(4,J) =PFAL(8,J)*PCD(2,J)-PFAL(6,J)*PCD(4,J)
      ENDDO
      ZW11 = PFAL(5,KPP)*PFAL(1,IJEN) + PBD(1,KPP)
      ZW12 = PFAL(5,KPP)*PFAL(2,IJEN) + PBD(2,KPP)
      ZW21 = PFAL(5,KPP)*PFAL(3,IJEN) + PBD(3,KPP)
      ZW22 = PFAL(5,KPP)*PFAL(4,IJEN) + PBD(4,KPP)
      ZDET = 1.0/(ZW11*ZW22-ZW12*ZW21)
      PFAL(6,KPP) = ZW11*ZDET
      PFAL(7,KPP) = ZW12*ZDET
      PFAL(8,KPP) = ZW21*ZDET
      PFAL(9,KPP) = ZW22*ZDET

      IF (KPN.NE.0) THEN
        DO JJ = KPN, KPP
          DO JK = 1, 9
            PFAL(JK,JJ-KPN) = PFAL(JK,JJ)
          ENDDO
        ENDDO
      ENDIF

! ------------------------------------------------------------

      RETURN
      END SUBROUTINE CCFHD
