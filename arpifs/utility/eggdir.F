      SUBROUTINE EGGDIR (PRPI, PRA, PDELX, PDELY, KPROF,
     & KBEG, KEND, KULOUT, PGX, PGY)
!****
!---------------------------------------------------------------------

!     GEOGRAPHY OF GRID-POINTS, ROTATION/PROJECTION FROM GEOGRAPHICAL
!     SPHERE TO ARPEGE-ALADIN
!     --------------------------------------------------------------------

!       ---------------------------------------------------
!     PURPOSE
!     -------
!      KNOWING THE PRECISE GEOGRAPHICAL TRANSFORMATION FROM
!      ARGUMENTS AND COMMON /YEMGGCM/, COMPUTES THE LOCATION
!      OF THE GEOGRAPHICAL POINTS GIVEN IN INPUT ON
!      ON THE ARPEGE-ALADIN GRID

!      MUST BE USED IN CONNECTION WITH SUBROUTINE EGGX
!      AFTER IT HAS INITIALIZED /YEMGGCM/

!     INPUT PARAMETERS
!     ----------------
!      PRPI : PI (3.14ETC)
!      PRA  : A, RADIUS OF PLANET
!      PDELX, PDELY : GRID SIZE IN M IF PROJECTION, OR IN RADIANS
!      KPROF : SIZE OF (1D) ARRAYS
!      KBEG, KEND : BEGINNING AND END POINTS OF CALCULATIONS
!      PGX(KPROF) : INPUT: TRUE GEOGRAPHICAL LONGITUDE IN RADIANS
!                          (SEE EGGX FOR CONVENTIONS)
!      PGY(KPROF) : INPUT : TRUE GEOGRAPHICAL LATITUDE IN RADIANS

!            IN SHORT, THE OUTPUT IS SUITABLE FOR USE IN EGGRVS

!      KULOUT : LOGICAL UNIT OF LISTING

!     IMPLICIT INPUT
!     --------------
!      COMMON /YEMGGCM/ MUST HAVE BEEN INITIALIZED

!     OUTPUT PARAMETERS
!     -----------------
!      PGX (KPROF):
!                   OUTPUT: X LOCATION OF POINTS, DISTANCE UNDER PROJECTION,
!                            RELATIVE ROTATED LONGITUDE UNDER ROTATION,
!                            ALWAYS DEFINED AS (JLON-KDLUN)*PDELX
!      PGY (KPROF):
!                   OUTPUT : Y LOCATION OF POINTS, DISTANCE UNDER PROJECTION,
!                            RELATIVE ROTATED LATITUDE UNDER ROTATION,
!                            ALWAYS DEFINED AS (JLAT-KDGUN)*PDELY
!            UNDER ROTATION, THE POSITION OF THE ORIGIN (XLAT1R,XLON1U)
!            IS HANDLED BY THIS SUBROUTINE : ONLY RELATIVE LOCATION
!            ARE GIVEN ON OUTPUT.

!     WRITTEN BY
!     ---------- ALAIN JOLY

!      ORIGINAL NORTHERN HEMISPHERE VERSION : 10/5/92
!      SOUTHERN HEMISPHERE VERSION : 27/1/93

!-------------------------------------------------------------------


      USE YEMGGCM  , ONLY : NYMGGI   ,NYMGGR   ,NYMGGWH  ,XLATR    ,
     &            XLONR    ,XGGPK    ,XLAT0R   ,XLON0U   ,XIPORE   ,
     &            XJPORE   ,XLON1R   ,XLON1U   ,XLAT1R   ,XLON2R   ,
     &            HSUD     ,XBETA

      IMPLICIT LOGICAL (L)

      REAL PGX(KPROF)
      REAL PGY(KPROF)


      ZRC=0.

      IF ( NYMGGI.NE.10 ) THEN
!        METTRE UN CALL ABOR1
        WRITE (KULOUT,*) '*** EGGDIR *** COMMON NON INITIALISE '
        STOP
      ENDIF

      IF ( HSUD.LT.0. ) THEN
        DO JJ = KBEG, KEND
          PGY(JJ) = ABS( PGY(JJ) )
        ENDDO
      ENDIF

!     INITIALISE ROTATION ANGLE AND OTHER CONSTANTS
!     ---------------------------------------------
      ZPIS2 = PRPI*0.5
      ZPIS4 = PRPI*0.25
      ZSECUR = 1.E-12
      ZSECAN = 1.E-05
      LLGWH = .FALSE.
      IF ( NYMGGWH.EQ.1 ) LLGWH = .TRUE.
!     CHECK LONGITUDES
      DO JJ = KBEG, KEND
        IF ( PGX(JJ).LT.0. ) THEN
          PGX(JJ) = PGX(JJ) + 2.*PRPI
        ENDIF
      ENDDO

!*
!----------------------------------------------------------------------
!     1.- DIRECT ROTATION
!     --------------------
      IF ( NYMGGR.NE.0 ) THEN
        DO JJ = KBEG, KEND
          ZSIN = COS( XLATR )*SIN( PGY(JJ) ) -
     &     SIN( XLATR )*COS( PGY(JJ) )*COS( PGX(JJ)-XLONR )
          ZLAT = ASIN( ZSIN )
          IF ( ABS(ZLAT).GE.ZPIS2 ) THEN
            ZLON = 0.
          ELSE
            ZCOS = COS( ZLAT )
            ZCOSO = ( SIN( XLATR )*SIN( PGY(JJ) ) +
     &       COS( XLATR )*COS( PGY(JJ) )*COS( PGX(JJ)-XLONR ) )/ZCOS
            ZCOSO = MIN(1.,MAX(-1.,ZCOSO))
            ZSINO = ( COS( PGY(JJ) )*SIN( PGX(JJ)-XLONR ) )/ZCOS
            ZSINO = MIN(1.,MAX(-1.,ZSINO))
            ZLON = ACOS( ZCOSO )
            IF ( ASIN( ZSINO ).LT.0. ) ZLON = 2.*PRPI - ZLON
          ENDIF
          PGX(JJ) = ZLON
          PGY(JJ) = ZLAT
        ENDDO
      ENDIF

!     CORRECTION OF POSITION IF DOMAIN ASTRIDE GREENWICH
!     --------------------------------------------------
      IF ( LLGWH ) THEN
        DO JJ = KBEG, KEND
          ZLIMIT=0.5*(XLON2R+XLON1R-ZPIS2)
          IF ( PGX(JJ).LT.XLON1R .AND. PGX(JJ).LT.ZLIMIT )
     &     PGX(JJ) = PGX(JJ) + 2.*PRPI
        ENDDO
      ENDIF

!     FINAL RESULT IN THE ABSENCE OF PROJECTION
!     -----------------------------------------
      IF ( XGGPK.LT.0. ) THEN
        DO JJ = KBEG, KEND
          PGX(JJ) = PGX(JJ) - XLON1U
          PGY(JJ) = PGY(JJ) - XLAT1R
        ENDDO
      ENDIF

!*
!------------------------------------------------------------------
!     2.- DIRECT STEREO-LAMBERT PROJECTION
!     ------------------------------------
      IF ( XGGPK.GT.0. ) THEN
        IF ( XGGPK.LT.1. ) THEN
          ZRC = PRA*( COS( XLAT0R )**(1.-XGGPK) )*
     &     ( (1.+SIN( XLAT0R ))**XGGPK )/XGGPK
          Z2PI = 2.*PRPI
          Z2PIPK = 2.*PRPI*XGGPK
          DO JJ = KBEG, KEND
            IF ( (PGX(JJ)-XLON0U) .GT. Z2PIPK ) THEN
              PGX(JJ) = PGX(JJ) - Z2PI
            ENDIF
          ENDDO
        ELSEIF ( XGGPK.EQ.1. ) THEN
          ZRC = PRA*( 1. + SIN( XLAT0R ) )
        ELSE
          WRITE (KULOUT,*) ' *** EGGDIR *** UNKNOWN PROJECTION '
        ENDIF
        ZXP = XIPORE*PDELX
        ZYP = XJPORE*PDELY

        DO JJ = KBEG, KEND
          ZRR = ZRC*( COS(PGY(JJ)) / 
     &     ( 1.+ SQRT(1.-COS(PGY(JJ))**2 ))  )**XGGPK    
          ZGAM = XGGPK*( PGX(JJ)-XLON0U ) - XBETA
          PGX(JJ) = ZXP + ZRR*SIN( ZGAM )
          PGY(JJ) = ZYP - HSUD*ZRR*COS( ZGAM )
        ENDDO
      ENDIF

!*
!----------------------------------------------------------------------
!     3.- DIRECT MERCATOR PROJECTION
!     ------------------------------
      IF ( XGGPK.EQ.0. ) THEN
        ZRC = PRA*COS( XLAT0R )
        ZXE = XIPORE*PDELX
        ZYE = XJPORE*PDELY
        ZSIBETA = SIN( XBETA )
        ZCOBETA = COS( XBETA )
        DO JJ = KBEG, KEND
          ZXP = ZXE + ZRC*( PGX(JJ)-XLON0U )
          ZYP = ZYE - ZRC*LOG( TAN(ZPIS4 - 0.5*PGY(JJ)) )
          PGX(JJ) = ZXP*ZCOBETA + ZYP*ZSIBETA
          PGY(JJ) = -ZXP*ZSIBETA + ZYP*ZCOBETA
        ENDDO
      ENDIF

      RETURN
      END SUBROUTINE EGGDIR
