#ifdef VPP
@OPTIONS NODOUBLE
#endif
      SUBROUTINE WRIMOVALD(KVERS, CLMOD, KUSED,KNINDAT,KNSSSSS,KNSTTYP,
     &           KNSMAX,KNFLEVG,KDEB,KFIN,LLMAP,KNROTEQ,KNSOTRP,KNGIV0,
     &           PERPK,PELONR,PELATR,PEBETA,PELON0,PELAT0,
     &           PELON1,PELAT1,PELON2,PELAT2,PRA,KNpppSh)

!**** *WRIMOVALD* -

!     Purpose.
!     --------
!        Write Header of movies file in 32 bits for aladin

!**   Interface.
!     ----------
!        *CALL* *WRIMOVALD


!     Method.
!     -------

!     Author.
!     -------

!     Modifications.
!     --------------
!        Original : 98-03-13
!     ------------------------------------------------------------------


      INTEGER (KIND=4) KUSED,KVERS,KNINDAT,KNSSSSS,KNSTTYP
      INTEGER (KIND=4) KNSMAX,KNFLEVG,KDEB,KFIN,KNROTEQ,KNSOTRP,KNGIV0
      REAL (KIND=4) ZERPK,ZELONR,ZELATR,ZEBETA,ZELON0,ZELAT0,ZELON1
      REAL (KIND=4) ZELAT1,ZELON2,ZELAT2,ZRA
      REAL (KIND=8) PERPK,PELONR,PELATR,PEBETA,PELON0,PELAT0,PELON1
      REAL (KIND=8) PELAT1,PELON2,PELAT2,PRA
      LOGICAL (KIND=4) LLMAP
      CHARACTER CLCOMM*30

       ZERPK=PERPK
       ZELONR=PELONR
       ZELATR=PELATR
       ZEBETA=PEBETA
       ZELON0=PELON0
       ZELAT0=PELAT0
       ZELON1=PELON1
       ZELAT1=PELAT1
       ZELON2=PELON2
       ZELAT2=PELAT2
       ZRA=PRA
       Write (KNpppSh) KVERS, CLMOD, KUSED
       Write (KNpppSh) KNINDAT,KNSSSSS,
     &                KNSTTYP,KNSMAX,KNFLEVG,
     &                KDEB,KFIN,
     &                LLMAP,KNROTEQ,KNSOTRP,KNGIV0,ZERPK,
     &                ZELONR,ZELATR,ZEBETA,ZELON0,ZELAT0,
     &                ZELON1,ZELAT1,ZELON2,ZELAT2,ZRA

      RETURN
      END SUBROUTINE WRIMOVALD
