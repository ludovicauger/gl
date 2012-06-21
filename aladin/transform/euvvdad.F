      SUBROUTINE EUVVDAD (KM,KFLEV,PU,PV,PVOR,PDIV,PUB,PVB)

!**** *EUVVDAD* - VOR and DIV computation in spectral space from
!                U AND V. The computation is done in two steps :
!                y-derivatives and x-derivatives
!                (and saving the mean of u and v components) - adjoint
!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *EUVVDAD(KM,KFLEV,PU,PV,PVOR,PDIV)

!        Explicit arguments :  
!        -------------------   KM    : meridional wavenumber
!                              KFLEV : number of levels
!                              PU    : U COMPONENT (OUTPUT)
!                              PV    : V COMPONENT (OUTPUT) 
!                              PVOR  : VORTICITY   (INPUT)
!                              PDIV  : DIVERGENCE  (INPUT)
!                              PUB   : Mean wind - U component
!                              PVB   : Mean wind - V component

!     Method.
!     -------

!     Externals.
!     ----------



!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation on TL and AD

!     Author.
!     -------
!        Andras Horanyi CNRM/GMAP/EXT

!     Modifications.
!     --------------
!        Original : 95-07-27
!        Modified : 96-08-12 A. Horanyi: rewrite transforms
!                            according to ARPEGE (based on EUVVD)
!     R. El Khatib : 98-04-01 mean wind as argument of subroutine
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGLG
      USE YEMDIM   , ONLY : NDGLSUR
      USE YEMGEO   , ONLY : EXWN     ,EYWN
      USE YEMLAP   , ONLY : NCPL2M

      IMPLICIT LOGICAL (L)

      INTEGER, INTENT(IN) :: KM, KFLEV
      REAL, INTENT(IN)  :: PVOR(NDGLSUR,2*KFLEV), PDIV(NDGLSUR,2*KFLEV)
      REAL, INTENT(IN)  :: PUB(KFLEV), PVB(KFLEV)
      REAL, INTENT(INOUT) :: PU (NDGLSUR,2*KFLEV), PV (NDGLSUR,2*KFLEV)


!*    3. Save mean value of u and v into spa1
!        ------------------------------------

      IF (KM.EQ.0) THEN
        DO JL=1,KFLEV
          IR=2*JL-1
          PU(1,IR) =  PUB(JL)
          PV(1,IR) =  PVB(JL)
        ENDDO
      ENDIF


!*    2. Compute vorticity and divergence
!        --------------------------------

      DO JGL=1,NCPL2M(KM),2
        IN=(JGL-1)/2
        ZIN=REAL(IN)*EYWN
        DO JF=1,2*KFLEV
          PU(JGL  ,JF)   = PU(JGL  ,JF) - ZIN*PVOR(JGL+1,JF)
          PU(JGL+1,JF)   = PU(JGL+1,JF) + ZIN*PVOR(JGL  ,JF)
          PV(JGL  ,JF)   = PV(JGL  ,JF) + ZIN*PDIV(JGL+1,JF)
          PV(JGL+1,JF)   = PV(JGL+1,JF) - ZIN*PDIV(JGL  ,JF) 
        ENDDO
      ENDDO

!     1. Compute du/dx and dv/dx
!        -----------------------

      ZIM=REAL(KM)*EXWN
      DO JF=1,KFLEV
        IJR=2*(JF-1)+1
        IJI=IJR+1
        DO JL=1,NDGLG
          PU(JL,IJI)= PU(JL,IJI)-ZIM*PDIV(JL,IJR)
          PU(JL,IJR)= PU(JL,IJR)+ZIM*PDIV(JL,IJI)
          PV(JL,IJI)= PV(JL,IJI)-ZIM*PVOR(JL,IJR)
          PV(JL,IJR)= PV(JL,IJR)+ZIM*PVOR(JL,IJI)
        ENDDO
      ENDDO

      RETURN
      END SUBROUTINE EUVVDAD
