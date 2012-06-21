      SUBROUTINE EGGRVS (PRPI, PRA, PDELX, PDELY, KPROF,
     & KBEG, KEND, KULOUT, PGELAM, PGELAT, PGM, PGNORX, PGNORY)
!****
!---------------------------------------------------------------------

!     GEOGRAPHY OF GRID-POINTS, INVERSION FROM GRID TO GEOGRAPHICAL SPHERE
!     ARPEGE-ALADIN
!     --------------------------------------------------------------------

!       ---------------------------------------------------
!     PURPOSE
!     -------
!      KNOWING THE PRECISE GEOGRAPHICAL TRANSFORMATION FROM
!      ARGUMENTS AND COMMON /YEMGGCM/, COMPUTES THE LOCATION
!      ON THEE GEOGRAPHICAL POINTS GIVEN IN INPUT BY THEIR LOCATION
!      ON THE ARPEGE-ALADIN GRID

!      MUST BE USED IN CONNECTION WITH SUBROUTINE EGGX
!      EITHER WITHIN IT OR AFTER IT

!     INPUT PARAMETERS
!     ----------------
!      PRPI : PI (3.14ETC)
!      PRA  : A, RADIUS OF PLANET
!      PDELX, PDELY : GRID SIZE IN M IF PROJECTION, OR IN RADIANS
!      KPROF : SIZE OF (1D) ARRAYS
!      KBEG, KEND : BEGINNING AND END POINTS OF CALCULATIONS
!      PGELAM(KPROF) : X LOCATION OF POINTS, DISTANCE UNDER PROJECTION,
!                            RELATIVE ROTATED LONGITUDE UNDER ROTATION,
!                      DEFINED AS (JLON-KDLUN)*PDELX
!      PGELAT(KPROF) : Y LOCATION OF POINTS, DISTANCE UNDER PROJECTION,
!                            RELATIVE ROTATED LATITUDE UNDER ROTATION,
!                      DEFINED AS (JLAT-KDGUN)*PDELY
!            UNDER ROTATION, THE POSITION OF THE ORIGIN (XLAT1R,XLON1U)
!            IS HANDLED BY THIS SUBROUTINE : ONLY RELATIVE LOCATION
!            NEED TO BE SPECIFIED
!      KULOUT : LOGICAL UNIT OF LISTING

!     IMPLICIT INPUT
!     --------------
!      COMMON /YEMGGCM/ MUST HAVE BEEN INITIALIZED

!     OUTPUT PARAMETERS
!     -----------------
!      PGELAM (KPROF): GEOGRAPHICAL LONGITUDE
!      PGELAT (KPROF): GEOGRAPHICAL LATITUDE
!      PGM    (KRPOF): MAP FACTOR
!      PGNORX (KPROF): PROJECTION OF GEOGRAPHICAL NORTH ON X
!      PGNORY (KPROF): PROJECTION OF GEOGRAPHICAL NORTH ON Y

!     WRITTEN BY
!     ---------- ALAIN JOLY

!      ORIGINAL NORTHERN HEMISPHERE VERSION : 27/2/92
!      SOUTHERN HEMISPHERE VERSION : 27/1/93
!     Modified:
!     --------
!   
!            98-05-07: P. Le Moigne :vectorization of eggrvs (LLSTOP)
!

!-------------------------------------------------------------------


      USE YEMGGCM  , ONLY : NYMGGI   ,NYMGGR   ,NYMGGWH  ,XLATR    ,
     &            XLONR    ,XGGPK    ,XRPKSM   ,XLAT0R   ,XLON0R   ,
     &            XLON0U   ,XIPORE   ,XJPORE   ,XGGM0    ,XLON1U   ,
     &            XLAT1R   ,HSUD     ,XBETA

      IMPLICIT LOGICAL (L)

      REAL PGELAM(KPROF)
      REAL PGELAT(KPROF)
      REAL PGM(KPROF)
      REAL PGNORX(KPROF)
      REAL PGNORY(KPROF)


      LLSTOP=.FALSE.
      IF ( NYMGGI.NE.10 ) THEN
!        METTRE UN CALL ABOR1
        WRITE (KULOUT,*) '*** EGGRVS *** COMMON NON INITIALISE '
        STOP
      ENDIF

!     INITIALISE ROTATION ANGLE AND OTHER CONSTANTS
!     ---------------------------------------------
      ZPIS2 = PRPI*0.5
      ZPIS4 = PRPI*0.25
      ZSECUR = 1.E-12
      ZSECAN = 1.E-05
      LLGWH = .FALSE.
      IF ( NYMGGWH.EQ.1 ) LLGWH = .TRUE.

      DO JJ = KBEG, KEND
        PGM(JJ) = 1.
        PGNORX(JJ) = 0.
        PGNORY(JJ) = 1.
      ENDDO

!     CORRECTION OF POSITION UNDER ROTATION ONLY
!     -------------------------------------------

      IF ( XGGPK.LT.0. ) THEN
        DO JJ = KBEG, KEND
          PGELAM(JJ) = XLON1U + PGELAM(JJ)
          IF ( PGELAM(JJ).GE.2.*PRPI )
     &     PGELAM(JJ) = PGELAM(JJ) - 2.*PRPI
          PGELAT(JJ) = XLAT1R + PGELAT(JJ)
        ENDDO
      ENDIF

!*
!--------------------------------------------------------------------
!     1.- REVERSE STEREO-LAMBERT PROJECTION
!     -------------------------------------
      IF ( XGGPK.GT.0. ) THEN
        ZRPKSM2 = XRPKSM*XRPKSM
        ZURA2 = 1./( PRA*PRA )
        Z2PIPK = 2.*PRPI*XGGPK

        DO JJ = KBEG, KEND
          ZX = PGELAM(JJ) - XIPORE*PDELX
          ZY = PGELAT(JJ) - XJPORE*PDELY
          ZDIST = (ZRPKSM2*( ZX*ZX + ZY*ZY )*ZURA2)**(1./(2.*XGGPK))

          ZLAT = ZPIS2 - 2.*ATAN( ZDIST )

          IF ( ZDIST .LT.ZSECUR ) THEN
!     THE POLE IS TOO NEAR TO DEFINE LONGITUDE
            ZLON = 0.
            IF ( XGGPK.NE.1. ) LLSTOP=.TRUE.
!     MAP FACTOR AT POLE FOR STEREOGRAPHIC PROJECTION
            ZGM = ( 1. + SIN( XLAT0R ) )/( 1. + SIN( ZLAT ) )

          ELSE

            IF ( HSUD.GT.0. ) THEN
              ZKDL = ATAN2( ZX,-ZY )
            ELSE
              ZKDL = ATAN2( ZX,ZY )
            ENDIF
            ZLON = XLON0R + (ZKDL + XBETA)/XGGPK
            IF ( ZLON.LT.0. ) ZLON = 2.*PRPI + ZLON
            ZGM = XGGM0*( COS( ZLAT )**(XGGPK-1.) )*
     &       ( ( 1. + SIN( ZLAT ) )**(-XGGPK) )

          ENDIF
          PGELAM(JJ) = ZLON
          PGELAT(JJ) = HSUD*ZLAT
          PGM(JJ) = ZGM
!     COMPONENTS OF VECTOR ROTATION MATRIX
          IF ( LLGWH ) ZLON = ZLON + 2.*PRPI
          IF ( XGGPK.LT.1. .AND. (ZLON-XLON0U) .GT. Z2PIPK )
     &     ZLON = ZLON - 2.*PRPI
          ZGAM = HSUD*(XGGPK*( ZLON - XLON0U ) - XBETA)
          PGNORX(JJ) = -SIN( ZGAM )
          PGNORY(JJ) = COS( ZGAM )
        ENDDO
        IF ( LLSTOP ) THEN
          WRITE (KULOUT,*) ' POLE WITHIN LAMBERT DOMAIN '
          STOP
        ENDIF
      ENDIF

!*
!--------------------------------------------------------------------
!     2.- REVERSE MERCATOR PROJECTION
!     -------------------------------
      IF ( XGGPK.EQ.0. ) THEN
        ZSIBETA = SIN( XBETA )
        ZCOBETA = COS( XBETA )
        DO JJ = KBEG, KEND
          ZY = PGELAM(JJ)*ZSIBETA + PGELAT(JJ)*ZCOBETA - XJPORE*PDELY
          ZDIST = EXP( -ZY/( PRA*COS(XLAT0R) ) )
          ZLAT = ZPIS2 - 2.*ATAN( ZDIST )

          ZGM = COS( XLAT0R )/COS( ZLAT )

          ZX = PGELAM(JJ)*ZCOBETA - PGELAT(JJ)*ZSIBETA - XIPORE*PDELX
          ZLON = XLON0U + ZX/( PRA*COS( XLAT0R ) )
          IF ( ZLON.GE.2.*PRPI ) ZLON = ZLON - 2.*PRPI

          PGELAM(JJ) = ZLON
          PGELAT(JJ) = ZLAT
          PGM(JJ) = ZGM
!     COMPONENTS OF VECTOR ROTATION MATRIX
          PGNORX(JJ) = ZSIBETA
          PGNORY(JJ) = ZCOBETA
        ENDDO
      ENDIF

!*
!--------------------------------------------------------------------
!     3.- REVERSE ROTATION
!     --------------------
      IF ( NYMGGR.NE.0 ) THEN
        DO JJ = KBEG, KEND
          ZLON = PGELAM(JJ)
          ZLAT = PGELAT(JJ)
          ZSINAG = SIN( XLATR )*COS( ZLAT )*COS( ZLON ) +
     &     COS( XLATR )*SIN( ZLAT )
          ZSINAG = MIN(1.,MAX(-1.,ZSINAG))
          ZLATG = ASIN( ZSINAG )
          IF ( ABS( ZLATG ).GE.ZPIS2 ) THEN
            ZLONG = 0.
          ELSE
            ZCOSA = COS( ZLATG )
            ZFUN = COS( XLATR )*COS( ZLAT )*COS( ZLON ) -
     &       SIN( XLATR )*SIN( ZLAT )
            ZCOSOG = ( COS( XLONR )*ZFUN - SIN( XLONR )*COS( ZLAT )*
     &       SIN( ZLON ) )/ZCOSA
            ZCOSOG = MIN(1.,MAX(-1.,ZCOSOG))
            ZSINOG = ( SIN( XLONR )*ZFUN + COS( XLONR )*COS( ZLAT )*
     &       SIN( ZLON ) )/ZCOSA
            ZSINOG = MIN(1.,MAX(-1.,ZSINOG))
            ZLONG = ACOS( ZCOSOG )
            IF ( ASIN(ZSINOG).LT.0. ) ZLONG = 2.*PRPI - ZLONG
          ENDIF
          PGELAM(JJ) = ZLONG
          PGELAT(JJ) = ZLATG
!     COMPONENTS OF ROTATION MATRIX DUE TO ROTATION
          ZCOLA = SQRT( ABS( 1. - (COS( XLATR )*SIN( ZLATG )-
     &     SIN( XLATR )*COS( ZLATG )*COS( ZLONG-XLONR ))**2 ) )
          IF ( ZCOLA.LT.ZSECUR ) THEN
            WRITE (KULOUT,*) ' *** EGGX QUASI ERROR ***',
     &       ' DOMAIN EXTENDS UP TO NEW POLE : IT IS PROBABLY TOO LARGE'
            ZNORY = 1.
            ZNORX = 0.
          ELSE
            ZNORY = ( COS( XLATR )*COS( ZLATG ) + SIN( XLATR )*
     &       SIN( ZLATG )*COS( ZLONG-XLONR ) )/ZCOLA
            ZNORX = - SIN( XLATR )*SIN( ZLONG-XLONR )/ZCOLA
          ENDIF
!     COMPOSITION OF THIS ROTATION WITH THE ONE RESULTING FROM PROJECTION
          ZNORYP = PGNORY(JJ)
          ZNORXP = PGNORX(JJ)
          PGNORY(JJ) = ZNORY*ZNORYP - ZNORX*ZNORXP
          PGNORX(JJ) = ZNORX*ZNORYP + ZNORY*ZNORXP
        ENDDO
      ENDIF

      RETURN
      END SUBROUTINE EGGRVS
