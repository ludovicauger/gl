#ifdef VPP
@OPTIONS NODOUBLE
#endif
      SUBROUTINE WRIMOPH(KNSTEP,PTSTEP,KLEV,CLCOMM,KBITS,KCOMPRESS,PRA,
     &           PRB,KSHORT,KNGPTOTG,KNPPPSH)

!**** *WRIMOPH* -

!     Purpose.
!     --------
!        Write Header of movies file in 32 bits

!**   Interface.
!     ----------
!        *CALL* *WRIMOPH
!     Author.
!     -------
!     Modifications.
!     --------------
!        Original : 98-03-13
!     ------------------------------------------------------------------


      INTEGER (KIND=4) KNSTEP,KLEV,KBITS,KCOMPRESS,KNGPTOTG
      INTEGER (KIND=4) KNPPPSH
      INTEGER (KIND=2) KSHORT(KNGPTOTG)
#ifdef CRAY
      REAL ZRA,ZRB,ZTSTEP
      REAL PRA,PRB,PTSTEP
#else
      REAL (KIND=4) ZRA,ZRB,ZTSTEP
      REAL (KIND=8) PRA,PRB,PTSTEP
#endif
      CHARACTER CLCOMM*30

      ZRA=PRA
      ZRB=PRB
      ZTSTEP=PTSTEP
      WRITE (KNPPPSH) KNSTEP,ZTSTEP,KLEV,CLCOMM,KBITS,
     &          KCOMPRESS,ZRA,ZRB
      WRITE (KNPPPSH) (KSHORT(JI),JI=1,KNGPTOTG)
 
      RETURN
      END SUBROUTINE WRIMOPH

