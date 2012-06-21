      SUBROUTINE UVTVDAD(KM,KFIELD,PEPSNM,PU,PV,PVOR,PDIV)


      USE YOMDIM   , ONLY : NSMAX    ,NTMAX    ,NLED4
      USE YOMLAP   , ONLY : NLTN     ,RN

#ifdef DOC

!**** *UVTVDAD* - Compute vor/div from u and v in spectral space

!     Purpose.
!     --------
!        To compute vorticity and divergence from u and v in spectral
!       space. Input u and v from KM to NSMAX+1, output vorticity and
!       divergence from KM to NSMAX.

!**   Interface.
!     ----------
!        CALL UVTVDAD(KM,KFIELD,PEPSNM,PU,PV,PVOR,PDIV)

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
!        D. Giard : 93-04-05 NLTN(.) instead of NSMAX+2-.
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


!*       1.2      COMPUTE VORTICITY AND DIVERGENCE.

      IF(KM.NE.0) THEN
        DO JN=KM,NTMAX
          IN=NLTN(JN)
          DO J=1,KFIELD
            IR=2*J-1
            II=IR+1

            PV(IN,II)=PV(IN,II)-ZKM*PVOR(IN,IR)
            PU(IN-1,IR)=PU(IN-1,IR)-
     &       RN(JN)*PEPSNM(JN+1)*PVOR(IN,IR)
            PU(IN+1,IR)=PU(IN+1,IR)+
     &       RN(JN+1)*PEPSNM(JN)*PVOR(IN,IR)

            PV(IN,IR)=PV(IN,IR)+ZKM*PVOR(IN,II)
            PU(IN-1,II)=PU(IN-1,II)-
     &       RN(JN)*PEPSNM(JN+1)*PVOR(IN,II)
            PU(IN+1,II)=PU(IN+1,II)+
     &       RN(JN+1)*PEPSNM(JN)*PVOR(IN,II)

            PU(IN,II)=PU(IN,II)-ZKM*PDIV(IN,IR)
            PV(IN-1,IR)=PV(IN-1,IR)+
     &       RN(JN)*PEPSNM(JN+1)*PDIV(IN,IR)
            PV(IN+1,IR)=PV(IN+1,IR)-
     &       RN(JN+1)*PEPSNM(JN)*PDIV(IN,IR)

            PU(IN,IR)=PU(IN,IR)+ZKM*PDIV(IN,II)
            PV(IN-1,II)=PV(IN-1,II)+
     &       RN(JN)*PEPSNM(JN+1)*PDIV(IN,II)
            PV(IN+1,II)=PV(IN+1,II)-
     &       RN(JN+1)*PEPSNM(JN)*PDIV(IN,II)

          ENDDO
        ENDDO
      ELSE
        DO JN=KM,NSMAX
          IN=NLTN(JN)
          DO J=1,KFIELD
            IR=2*J-1
            PU(IN-1,IR)=PU(IN-1,IR)-
     &       RN(JN)*PEPSNM(JN+1)*PVOR(IN,IR)
            PU(IN+1,IR)=PU(IN+1,IR)+
     &       RN(JN+1)*PEPSNM(JN)*PVOR(IN,IR)
            PV(IN-1,IR)=PV(IN-1,IR)+
     &       RN(JN)*PEPSNM(JN+1)*PDIV(IN,IR)
            PV(IN+1,IR)=PV(IN+1,IR)-
     &       RN(JN+1)*PEPSNM(JN)*PDIV(IN,IR)
          ENDDO
        ENDDO
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE UVTVDAD

