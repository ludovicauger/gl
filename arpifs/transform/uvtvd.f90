      SUBROUTINE UVTVD(KM,KFIELD,PEPSNM,PU,PV,PVOR,PDIV)


      USE YOMDIM   , ONLY : NTMAX    ,NLED4
      USE YOMLAP   , ONLY : NLTN     ,RN

#ifdef DOC

!**** *UVTVD* - Compute vor/div from u and v in spectral space

!     Purpose.
!     --------
!        To compute vorticity and divergence from u and v in spectral
!       space. Input u and v from KM to NTMAX+1, output vorticity and
!       divergence from KM to NTMAX.

!**   Interface.
!     ----------
!        CALL UVTVD(KM,KFIELD,PEPSNM,PU,PV,PVOR,PDIV)

!        Explicit arguments :  KM - zonal wave-number
!        --------------------  KFIELD - number of fields (levels)
!                              PEPSNM - REPSNM for wavenumber KM
!                              PU - u wind component for zonal
!                                   wavenumber KM
!                              PV - v wind component for zonal
!                                   wavenumber KM
!                              PVOR - vorticity for zonal
!                                     wavenumber KM
!                              PDIV - divergence for zonal
!                                     wavenumber KM


!     Method.  See ref.
!     -------

!     Externals.  None.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 91-07-01
!        D. Giard : NTMAX instead of NSMAX
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)
      REAL PVOR(NLED4,2*KFIELD),PDIV(NLED4,2*KFIELD)
      REAL PU  (NLED4,2*KFIELD),PV  (NLED4,2*KFIELD)
      REAL PEPSNM(0:NTMAX+2)

!     ------------------------------------------------------------------


!*       1.    COMPUTE U V FROM VORTICITY AND DIVERGENCE.
!              ------------------------------------------

      ZKM=KM

!*       1.1      SET N=KM-1 COMPONENT TO 0 FOR U AND V
      IN=NLTN(KM-1)
      DO J=1,2*KFIELD
        PU(IN,J)=0.0
        PV(IN,J)=0.0
      ENDDO

!*       1.2      COMPUTE VORTICITY AND DIVERGENCE.

      IF(KM.NE.0) THEN
        DO JN=KM,NTMAX
          IN=NLTN(JN)
!DIR$ IVDEP
!OCL NOVREC
          DO J=1,KFIELD
            IR=2*J-1
            II=IR+1
            PVOR(IN,IR)=-ZKM*PV(IN,II)-
     &       RN(JN)*PEPSNM(JN+1)*PU(IN-1,IR)+
     &       RN(JN+1)*PEPSNM(JN)*PU(IN+1,IR)
            PVOR(IN,II)=+ZKM*PV(IN,IR)-
     &       RN(JN)*PEPSNM(JN+1)*PU(IN-1,II)+
     &       RN(JN+1)*PEPSNM(JN)*PU(IN+1,II)
            PDIV(IN,IR)=-ZKM*PU(IN,II)+
     &       RN(JN)*PEPSNM(JN+1)*PV(IN-1,IR)-
     &       RN(JN+1)*PEPSNM(JN)*PV(IN+1,IR)
            PDIV(IN,II)=+ZKM*PU(IN,IR)+
     &       RN(JN)*PEPSNM(JN+1)*PV(IN-1,II)-
     &       RN(JN+1)*PEPSNM(JN)*PV(IN+1,II)
          ENDDO
        ENDDO
      ELSE
        DO JN=KM,NTMAX
          IN=NLTN(JN)
          DO J=1,KFIELD
            IR=2*J-1
            PVOR(IN,IR)=-
     &       RN(JN)*PEPSNM(JN+1)*PU(IN-1,IR)+
     &       RN(JN+1)*PEPSNM(JN)*PU(IN+1,IR)
            PDIV(IN,IR)=
     &       RN(JN)*PEPSNM(JN+1)*PV(IN-1,IR)-
     &       RN(JN+1)*PEPSNM(JN)*PV(IN+1,IR)
          ENDDO
        ENDDO
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE UVTVD
