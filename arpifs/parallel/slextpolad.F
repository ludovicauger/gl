      SUBROUTINE SLEXTPOLAD(KFLDSLB,PB1A,PARSLB)
!****-------------------------------------------------------------------
!**** *SLEXTPOL* - Semi-Lagrangian communication: Special Pole treatment
!****-------------------------------------------------------------------
!     Purpose.  WARNING NOT READY!!!!!!
!     --------
!**   Interface.
!     ----------
!        *CALL* *SLEXTPOL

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
!        MPP Group *ECMWF*

!     Modifications.
!     --------------
!        Original : 95-10-01
!     ------------------------------------------------------------------

      USE YOMSC2   , ONLY : NSLWIDE
      USE YOMMP    , ONLY : NSLSTA   ,NSLONL   ,NSLOFF   ,NASLB1   ,
     &            NFRSTLOFF,MYFRSTACTLAT,MYLSTACTLAT
      USE YOMDIM   , ONLY : NDGLG    ,NDGSAG   ,NDGENG
      USE YOMGEM   , ONLY : NLOENG

      IMPLICIT LOGICAL (L)

      REAL PB1A(NASLB1,KFLDSLB,1)
      REAL PARSLB(KFLDSLB)

! Search through all latitudes within halo region

      ILSB=MAX(NDGSAG,MYFRSTACTLAT-NSLWIDE)-NFRSTLOFF
      ILFB=MIN(NDGENG,MYLSTACTLAT +NSLWIDE)-NFRSTLOFF

! If complete latitude present we correct for additional points
! required at start/finish for interpolation star.

      DO JL=ILSB,ILFB
        IF (NLOENG(JL+NFRSTLOFF).EQ.NSLONL(JL)) THEN
          IST =NSLOFF(JL)-1
          IEND=NSLOFF(JL)+NLOENG(JL+NFRSTLOFF)
          DO JFLD=1,KFLDSLB
            PB1A(IST+3,JFLD,1)=PB1A(IST+3,JFLD,1)+PB1A(IEND+2,JFLD,1)
            PB1A(IST+2,JFLD,1)=PB1A(IST+2,JFLD,1)+PB1A(IEND+1,JFLD,1)
            PB1A(IEND ,JFLD,1)=PB1A(IEND ,JFLD,1)+PB1A(IST +1,JFLD,1)
          ENDDO
        ENDIF
      ENDDO

! fix extra data required that has not been communicated
! 1) pole mimics from core data
! 2) end of latitude star copies (extmerb equivalent operations)

      DO JL=ILSB,ILFB

        ILG=JL+NFRSTLOFF
        IF (ILG.EQ.NDGSAG.OR.ILG.EQ.NDGSAG+1.OR.ILG.EQ.NDGENG.OR.
     &      ILG.EQ.NDGENG-1) THEN

          IF (ILG.EQ.NDGSAG) THEN
            IFG=2
          ELSEIF (ILG.EQ.NDGSAG+1) THEN
            IFG=1
          ELSEIF (ILG.EQ.NDGENG) THEN
            IFG=NDGLG-1
          ELSEIF (ILG.EQ.NDGENG-1) THEN
            IFG=NDGLG
          ENDIF

! local view also required

          IL=ILG-NFRSTLOFF
          IF=IFG-NFRSTLOFF

! determine which mimic points come from this processors core region

          DO JLP=NSLSTA(IL),NSLONL(IL)+NSLSTA(IL)-1
            ILPT=MOD(JLP-1+NLOENG(ILG),NLOENG(ILG))+1
            IPT =MOD(ILPT-NSLSTA(IL)+NLOENG(ILG),NLOENG(ILG))+NSLOFF(IL)
            IPTF=MOD(ILPT-NSLSTA(IF)+NLOENG(IFG),NLOENG(IFG))+NSLOFF(IF)

! The mirrored latitudes close to the poles require correction for 
! symmetric and antisymmetric properties (rparsl1)

            DO JFLD=1,KFLDSLB
              PB1A(IPT+1,JFLD,1)=PARSLB(JFLD)*PB1A(IPT+1,JFLD,1)
            ENDDO

! update only if the polar mimic points are required on this processor

            IF (NSLOFF(IF).LE.IPTF.AND.IPTF.LE.NSLOFF(IF)+NSLONL(IF)-1)
     &        THEN
              DO JFLD=1,KFLDSLB
                PB1A(IPTF+1,JFLD,1)=PB1A(IPTF+1,JFLD,1)+
     &           PB1A(IPT+1,JFLD,1)
              ENDDO
            ENDIF
          ENDDO

        ENDIF

      ENDDO

      RETURN
      END SUBROUTINE SLEXTPOLAD
