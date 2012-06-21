      SUBROUTINE FPEXTPOL(KFLDFPB,PB1A,PARFPB)


      USE YOMSC2   , ONLY : NFPWIDE
      USE YOMMP    , ONLY : NFPSTA   ,NFPONL   ,NFPOFF   ,NAFPB1   ,
     &            NFRSTLOFF,MYFRSTACTLAT,MYLSTACTLAT
      USE YOMDIM   , ONLY : NDGLG    ,NDGSAG   ,NDGENG
      USE YOMGEM   , ONLY : NLOENG

#ifdef DOC

!****-------------------------------------------------------------------
!**** *FPEXTPOL* - Communication for horizontal interpolations: 
!                  Special Pole treatment.
!                  Is currently coded without points at the poles (LRPOLE=.F.).

!                  This routine is called only if distributed memory.
!                  Computations are DM-local.
!                  This routine assumes that there are exactly three 
!                  extra-longitudes: jlon=0, jlon=ndlon+1, jlon=ndlon+2.
!****-------------------------------------------------------------------
!     Purpose.
!     --------
!**   Interface.
!     ----------
!        *CALL* *FPEXTPOL(...)*

!        Explicit arguments :
!        --------------------
!        INPUT:
!        - KFLDFPB    : number of fields.
!        - PARFPB     : parity for extra-polar calculations.

!        INPUT/OUTPUT:
!        - PB1A       : fields to be computed at the extra-polar latitudes.

!        Implicit arguments :
!        --------------------

!     Externals.
!     ----------
!      None.
!      Is called by SCAN2MSM/DM, CPCLIMO.

!     Method.
!     -------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.
!        Documentation about distributed memory.

!     Author.
!     -------
!       K. YESSAD (MARCH 1997), after routine SLEXTPOL, has been coded
!        for any value of NDGSUR.

!     Modifications.
!     --------------

!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL (L)

!     INPUT/OUTPUT:
      REAL,INTENT(INOUT) :: PB1A(NAFPB1,KFLDFPB,1)
!     INPUT:
      INTEGER,INTENT(IN) :: KFLDFPB
      REAL,INTENT(IN) :: PARFPB(KFLDFPB)

!     ** Search through all latitudes within halo region.

      ILSB=MAX(NDGSAG,MYFRSTACTLAT-NFPWIDE)-NFRSTLOFF
      ILFB=MIN(NDGENG,MYLSTACTLAT +NFPWIDE)-NFRSTLOFF

!     ** Fix extra data required that has not been communicated:
!        1) pole mimics from core data.
!        2) end of latitude star copies (extmerb equivalent operations).

      DO JGLLOC=ILSB,ILFB

        IGLGLO=JGLLOC+NFRSTLOFF
        LLNOR=(IGLGLO.GE.NDGSAG).AND.(IGLGLO.LE.0)
        LLSUD=(IGLGLO.GE.NDGLG+1).AND.(IGLGLO.LE.NDGENG)

        IF (LLNOR.OR.LLSUD) THEN

          IF (LLNOR) IGLSGLO=1-IGLGLO
          IF (LLSUD) IGLSGLO=2*NDGLG+1-IGLGLO

!         * Local view also required.

          IGLLOC=IGLGLO-NFRSTLOFF
          IGLSLOC=IGLSGLO-NFRSTLOFF

!         * Determine which mimic points come from this processors core region.

          DO JLP=NFPSTA(IGLLOC),NFPONL(IGLLOC)+NFPSTA(IGLLOC)-1

            ILPT=MOD(JLP-1+NLOENG(IGLGLO),NLOENG(IGLGLO))+1
            IPT =NFPOFF(IGLLOC)+
     &       MOD(ILPT-NFPSTA(IGLLOC)+NLOENG(IGLGLO),NLOENG(IGLGLO))
            IPTF=NFPOFF(IGLSLOC)+
     &       MOD(ILPT-NFPSTA(IGLSLOC)+NLOENG(IGLSGLO),NLOENG(IGLSGLO))

!           update only if the polar mimic points are required on this processor

            IF ( (NFPOFF(IGLSLOC).LE.IPTF).AND.
     &           (IPTF.LE.NFPOFF(IGLSLOC)+NFPONL(IGLSLOC)-1) ) THEN
              DO JFLD=1,KFLDFPB
                PB1A(IPT+1,JFLD,1)=PB1A(IPTF+1,JFLD,1)
              ENDDO
            ENDIF

!           The mirrored latitudes close to the poles require correction for 
!           symmetric and antisymmetric properties (PARFPB).

            DO JFLD=1,KFLDFPB
              PB1A(IPT+1,JFLD,1)=PARFPB(JFLD)*PB1A(IPT+1,JFLD,1)
            ENDDO

          ENDDO

        ENDIF

      ENDDO

!     ** If complete latitude present we correct for additional points
!        required at start/finish for interpolation star.

      DO JGLLOC=ILSB,ILFB
        IF (NLOENG(JGLLOC+NFRSTLOFF).EQ.NFPONL(JGLLOC)) THEN
          IST =NFPOFF(JGLLOC)-1
          IEND=NFPOFF(JGLLOC)+NLOENG(JGLLOC+NFRSTLOFF)
          DO JFLD=1,KFLDFPB
            PB1A(IST +1,JFLD,1)=PB1A(IEND ,JFLD,1)
            PB1A(IEND+1,JFLD,1)=PB1A(IST+2,JFLD,1)
            PB1A(IEND+2,JFLD,1)=PB1A(IST+3,JFLD,1)
          ENDDO
        ENDIF
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE FPEXTPOL
