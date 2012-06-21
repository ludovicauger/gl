      SUBROUTINE ESLEXTPOL(KASLB1,KFLDSLB1,PB1A)
!****----------------------------------------------------------------------
!**** *ESLEXTPOL* - Semi-Lagrangian communication: Special Bound. treatment
!****----------------------------------------------------------------------
!     Purpose.
!     --------
!**   Interface.
!     ----------
!        *CALL* *ESLEXTPOL

!        Explicit arguments :  None.
!        --------------------

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        MPP Group *ECMWF*, adjusted by Radmila Bubnova for Aladin

!     Modifications.
!     --------------
!        Original : 96-06-28
!     ------------------------------------------------------------------

      USE YOMSC2   , ONLY : NSLWIDE 
      USE YOMMP    , ONLY : NSLONL   ,NSLOFF   ,NFRSTLOFF,
     &            MYFRSTACTLAT,MYLSTACTLAT
      USE YOMDIM   , ONLY : NDGSAG   ,NDLON    ,NDGUXG   ,NDLUXG

      IMPLICIT LOGICAL (L)

      REAL PB1A(KASLB1,KFLDSLB1)

! Search through all latitudes within halo region

      ILSB=MAX(NDGSAG,MYFRSTACTLAT-NSLWIDE)-NFRSTLOFF
      ILFB=MIN(NDGUXG,MYLSTACTLAT +NSLWIDE)-NFRSTLOFF

! there is no pole mimics for aladin : we just extend the
! domain by one column to the left and by two column to the
! right as does EXTX in vectorial version.

      DO JL=ILSB,ILFB
        IF (NDLON.EQ.NSLONL(JL)) THEN
          IST =NSLOFF(JL)-1
          IEND=NSLOFF(JL)+NDLUXG                 
          DO JFLD=1,KFLDSLB1
            PB1A(IST +1,JFLD)=PB1A(IST+2 ,JFLD)
            PB1A(IEND+1,JFLD)=PB1A(IEND,JFLD)
            PB1A(IEND+2,JFLD)=PB1A(IEND,JFLD)
          ENDDO
        ENDIF
      ENDDO

      RETURN
      END SUBROUTINE ESLEXTPOL
