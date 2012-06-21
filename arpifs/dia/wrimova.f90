#ifdef VPP
@OPTIONS NODOUBLE
#endif
      SUBROUTINE WRIMOVA(KVERS, CLMOD, KUSED,KNINDAT,KNSSSSS,KNSTTYP,
     &           PRSTRET,PRLOCEN,PRMUCEN,KNDLON,KNDGLG,KNSMAX,KNFLEVG,
     &           PRLATIG,KNLOENG,KNDGSAG,KNDGENG,KNpppSh)

!**** *WRIMOVA* -

!     Purpose.
!     --------
!        Write Header of movies file in 32 bits

!**   Interface.
!     ----------
!        *CALL* *WRIMOVA*


!     Method.
!     -------

!     Author.
!     -------

!     Modifications.
!     --------------
!        Original : 98-03-13
!     ------------------------------------------------------------------


      INTEGER (KIND=4) KUSED,KVERS,KNINDAT,KNSSSSS,KNSTTYP,KNDLON
      INTEGER (KIND=4) KNDGLG,KNSMAX,KNFLEVG,KNLOENG(KNDGSAG:KNDGENG)
      INTEGER (KIND=4) KNDLUXG,KNDLUNG,KNDGUXG,KNDGUNG,KNROTEQ,KNSOTRP
      INTEGER (KIND=4) KNGIV0
#ifdef CRAY
      REAL ZRSTRET,ZRLOCEN,ZRMUCEN,ZRLATIG(KNDGSAG:KNDGENG)
      REAL PRSTRET,PRLOCEN,PRMUCEN,PRLATIG(KNDGSAG:KNDGENG)
#else
      REAL (KIND=4) ZRSTRET,ZRLOCEN,ZRMUCEN,ZRLATIG(KNDGSAG:KNDGENG)
      REAL (KIND=8) PRSTRET,PRLOCEN,PRMUCEN,PRLATIG(KNDGSAG:KNDGENG)
#endif
      CHARACTER CLMOD*4

       ZRSTRET=PRSTRET
       ZRLOCEN=PRLOCEN
       ZRMUCEN=PRMUCEN
       Write (KNpppSh) KVERS, CLMOD, KUSED
       Write (KNpppSh) KNINDAT,KNSSSSS,
     &                KNSTTYP,ZRSTRET,ZRLOCEN,ZRMUCEN,
     &                KNDLON,KNDGLG,KNSMAX,KNFLEVG
!     * Latitudes of gaussian grid
        ZRLATIG(1:KNdglg)=PRLATIG(1:KNdglg)
        Write (KNpppSh) (ZRLATIG(JLat),JLat=1,KNdglg)
!     * Number of points par latitude
        Write (KNpppSh) (KNLOENG(JLat),JLat=1,KNdglg)

      RETURN
      END SUBROUTINE WRIMOVA

