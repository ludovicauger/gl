      SUBROUTINE CAINSU (PLAT, PRESS, PSTRET, KLEV, KTASK)
!****-------------------------------------------------------------------
!**** DK CAINSU : determiner les parametres du modele statistique en un point
!****    ------
!****  Auteurs :     YD 09/89, PM 07/92, VC 08/92, PM 01/93, VC 04/94
!****-------------------------------------------------------------------
!*** ENTREES:  PLAT  : LAT DU PT
!*** -------   PRESS : PRESSIONS DU PT
!***           PSTRET: Fonction de l'etirement
!***           KLEV  : NOMBRE DE NIVEAUX
!***           KTASK : NUMERO DE TACHE
!***           COMMON "QACOSS"
!***
!*** SORTIE:   COMMON "QACOST"
!*** -------
!*** COMMONS:  YOMCST - QAPASS - QACOSS - QAPABL - QACOST
!*** -------
!
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!****-------------------------------------------------------------------


      USE YOMCST   , ONLY : RPI
      USE QAPASS   , ONLY : JPNVS    ,JPBLS
      USE QACOSS   , ONLY : XPPRS    ,XPLRS    ,XPOHZ    ,XPOHUD   ,
     &            XPOSST   ,XPOHHU   ,XRMU     ,XRNU     ,XPOVZ    ,
     &            XPOVH
      USE QACOST   , ONLY : QPOHZ    ,QPOHUD   ,QPOSST   ,QRMU     ,
     &            QRNU     ,QPOHHU   ,QPOVZ    ,QPOVH


      INTEGER KLEV, KTASK
      REAL    PLAT, PRESS(KLEV), PSTRET(2), ZTPRESPS(KLEV)
      REAL    ZPINF(0:KLEV), ZPSUP(0:KLEV), ZPDLP(0:KLEV), ZMPRESPS
      INTEGER ILEV(0:KLEV)
      REAL    ZLAT, ZPOS, ZPON
      INTEGER ILATS, ILATN

!**---------------------------------------------------------------------
!**  - 1 - Recherche de la localisation verticale.
!**        --------------------------------------
!**

      DO JLEV = 1 , KLEV
        ZTPRESPS(JLEV) = EXP(PRESS(JLEV))
        IF (PRESS(JLEV) .LT. XPLRS(1)) THEN
          ILEV(JLEV) = 2
          ZPINF(JLEV) = 1.
          ZPSUP(JLEV) = 0.
          ZPDLP(JLEV) = 1.
        ELSEIF (PRESS(JLEV) .GE. XPLRS(JPNVS)) THEN
          ILEV(JLEV) = JPNVS
          ZPINF(JLEV) = 0.
          ZPSUP(JLEV) = 1.
          ZPDLP(JLEV) = 1.
        ELSE
          DO JNIV = 2 , JPNVS
            IF (PRESS(JLEV) .LT. XPLRS(JNIV)) GOTO 112
          ENDDO
          CALL ABOR1('CAINSU: PB INEXPLICABLE')
 112      CONTINUE
          ILEV(JLEV) = JNIV
          ZPINF(JLEV) = XPPRS(JNIV) - ZTPRESPS(JLEV)
          ZPSUP(JLEV) = ZTPRESPS(JLEV) - XPPRS(JNIV-1)
          ZPDLP(JLEV) = 1./ (XPPRS(JNIV) - XPPRS(JNIV-1))
        ENDIF
      ENDDO

! pression moyenne et niveau moyen de reference
! ZMPRESPS n'est pas necessairement entre XPPRS(ILEV(0)) et XPPRS(ILEV(0)-1)

      ZMPRESPS = SUM(ZTPRESPS) / REAL(KLEV)

      ILEV(0) = 0
      DO JLEV = 1 , KLEV
        ILEV(0) = ILEV(0) + ILEV(JLEV)
      ENDDO
      ILEV(0) = ILEV(0) / KLEV

      ZPINF(0) = XPPRS(ILEV(0)) - ZMPRESPS
      ZPSUP(0) = ZMPRESPS - XPPRS(ILEV(0)-1)
      ZPDLP(0) = 1./ (ZPINF(0) + ZPSUP(0))

!**---------------------------------------------------------------------
!**  - 2 - Recherche de la localisation horizontale.
!**        ----------------------------------------
!**

      ZLAT  = PLAT / RPI * 2. * REAL(JPBLS+1)
      ILATS = NINT ( ZLAT )
      ILATN = ILATS + 1
      ZPON  = ZLAT + 0.5 - REAL(ILATS)
      ZPOS  = 1. - ZPON

!**---------------------------------------------------------------------
!**  - 3 - Traitement des points aux poles et des autres.
!**        ---------------------------------------------
!**

      IF ( ILATS .EQ. -JPBLS-1 .OR. ILATS .EQ. JPBLS+1) THEN
!        IF (ILATS .EQ. -JPBLS-1) ILATR = ILATN
        ILATR = ILATN
        IF (ILATS .EQ.  JPBLS+1) ILATR = ILATS

        DO JLEV = 0 , KLEV
          QPOHZ(JLEV,KTASK)   = (XPOHZ(ILATR,ILEV(JLEV)  )*ZPSUP(JLEV)+
     &     XPOHZ(ILATR,ILEV(JLEV)-1)*ZPINF(JLEV))
     &     * ZPDLP(JLEV) * PSTRET(1)
          QPOHUD(JLEV,KTASK)  = (XPOHUD(ILATR,ILEV(JLEV)  )*ZPSUP(JLEV)+
     &     XPOHUD(ILATR,ILEV(JLEV)-1)*ZPINF(JLEV))
     &     * ZPDLP(JLEV) * PSTRET(1)
          QRMU(JLEV,KTASK)    = (XRMU(ILATR,ILEV(JLEV)  )*ZPSUP(JLEV)+
     &     XRMU(ILATR,ILEV(JLEV)-1)*ZPINF(JLEV))
     &     * ZPDLP(JLEV)
          QRNU(JLEV,KTASK)    = (XRNU(ILATR,ILEV(JLEV)  )*ZPSUP(JLEV)+
     &     XRNU(ILATR,ILEV(JLEV)-1)*ZPINF(JLEV))
     &     * ZPDLP(JLEV) * PSTRET(2)
          QPOHHU(JLEV,KTASK)  = (XPOHHU(ILATR,ILEV(JLEV)  )*ZPSUP(JLEV)+
     &     XPOHHU(ILATR,ILEV(JLEV)-1)*ZPINF(JLEV))
     &     * ZPDLP(JLEV) * PSTRET(1)
          QPOVZ(JLEV,KTASK)  = (XPOVZ(ILATR,ILEV(JLEV)  )*ZPSUP(JLEV)+
     &     XPOVZ(ILATR,ILEV(JLEV)-1)*ZPINF(JLEV))
     &     * ZPDLP(JLEV)
          QPOVH(JLEV,KTASK)  = (XPOVH(ILATR,ILEV(JLEV)  )*ZPSUP(JLEV)+
     &     XPOVH(ILATR,ILEV(JLEV)-1)*ZPINF(JLEV))
     &     * ZPDLP(JLEV)
        ENDDO
        QPOSST(KTASK)  =  XPOSST(ILATR) * PSTRET(1)
      ELSE
        DO JLEV = 0 , KLEV
          QPOHZ(JLEV,KTASK)  =(( (XPOHZ(ILATS,ILEV(JLEV)  )*ZPSUP(JLEV)+
     &     XPOHZ(ILATS,ILEV(JLEV)-1)*ZPINF(JLEV))
     &     ) * ZPOS
     &     + ( (XPOHZ(ILATN,ILEV(JLEV)  )*ZPSUP(JLEV)+
     &     XPOHZ(ILATN,ILEV(JLEV)-1)*ZPINF(JLEV))
     &     ) * ZPON ) * ZPDLP(JLEV) * PSTRET(1)
          QPOHUD(JLEV,KTASK) =(( (XPOHUD(ILATS,ILEV(JLEV)  )*
     &     ZPSUP(JLEV)+
     &     XPOHUD(ILATS,ILEV(JLEV)-1)*ZPINF(JLEV))
     &     ) * ZPOS
     &     + ( (XPOHUD(ILATN,ILEV(JLEV)  )*ZPSUP(JLEV)+
     &     XPOHUD(ILATN,ILEV(JLEV)-1)*ZPINF(JLEV))
     &     ) * ZPON ) * ZPDLP(JLEV) * PSTRET(1)
          QRMU(JLEV,KTASK)   =(( (XRMU(ILATS,ILEV(JLEV)  )*ZPSUP(JLEV)+
     &     XRMU(ILATS,ILEV(JLEV)-1)*ZPINF(JLEV))
     &     ) * ZPOS
     &     + ( (XRMU(ILATN,ILEV(JLEV)  )*ZPSUP(JLEV)+
     &     XRMU(ILATN,ILEV(JLEV)-1)*ZPINF(JLEV))
     &     ) * ZPON ) * ZPDLP(JLEV)
          QRNU(JLEV,KTASK)   =(( (XRNU(ILATS,ILEV(JLEV)  )*ZPSUP(JLEV)+
     &     XRNU(ILATS,ILEV(JLEV)-1)*ZPINF(JLEV))
     &     ) * ZPOS
     &     + ( (XRNU(ILATN,ILEV(JLEV)  )*ZPSUP(JLEV)+
     &     XRNU(ILATN,ILEV(JLEV)-1)*ZPINF(JLEV))
     &     ) * ZPON ) * ZPDLP(JLEV) * PSTRET(2)
          QPOHHU(JLEV,KTASK) =(( (XPOHHU(ILATS,ILEV(JLEV)  )*
     &     ZPSUP(JLEV)+
     &     XPOHHU(ILATS,ILEV(JLEV)-1)*ZPINF(JLEV))
     &     ) * ZPOS
     &     + ( (XPOHHU(ILATN,ILEV(JLEV)  )*ZPSUP(JLEV)+
     &     XPOHHU(ILATN,ILEV(JLEV)-1)*ZPINF(JLEV))
     &     ) * ZPON ) * ZPDLP(JLEV) * PSTRET(1)
          QPOVZ(JLEV,KTASK)  =(( (XPOVZ(ILATS,ILEV(JLEV)  )*ZPSUP(JLEV)+
     &     XPOVZ(ILATS,ILEV(JLEV)-1)*ZPINF(JLEV))
     &     ) * ZPOS
     &     + ( (XPOVZ(ILATN,ILEV(JLEV)  )*ZPSUP(JLEV)+
     &     XPOVZ(ILATN,ILEV(JLEV)-1)*ZPINF(JLEV))
     &     ) * ZPON ) * ZPDLP(JLEV)
          QPOVH(JLEV,KTASK)  =(( (XPOVH(ILATS,ILEV(JLEV)  )*ZPSUP(JLEV)+
     &     XPOVH(ILATS,ILEV(JLEV)-1)*ZPINF(JLEV))
     &     ) * ZPOS
     &     + ( (XPOVH(ILATN,ILEV(JLEV)  )*ZPSUP(JLEV)+
     &     XPOVH(ILATN,ILEV(JLEV)-1)*ZPINF(JLEV))
     &     ) * ZPON ) * ZPDLP(JLEV)
        ENDDO
        QPOSST(KTASK) = ( XPOSST(ILATS)*ZPOS + XPOSST(ILATN)*ZPON )
     &   * PSTRET(1)
      ENDIF

!**------------------------------------------------------------------------
      RETURN
      END SUBROUTINE CAINSU
