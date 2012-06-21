      SUBROUTINE HORIBL(PARIN,KDLON,KDGL,KDGSA,KDGEN,KLOEN,PLATIN,
     &              PTSIN,PLSMIN,PTSOUT,PLSMOUT,KLSIM,KBINL,KVEKT,
     &              PAROUT,PLAT,PLON,KLEN)

!**** *HORIBL* - Horizontal interpolation of the model grid points fields
!****            from a truncature to another.
!****
!****            Possibility to use either bilinear interpolation
!****            from the nearest 4 points or interpolation from the
!****            nearest 12 points with Lagrangian polynomials.
!****
!****            Possibility to use the land/see/ice mask


!  *!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!*
!  *                                                               *
!  *    INPUT GRID IS TAKEN HERE ALWAYS OF TYPE  LRPOLE = .FALSE.  *
!  *                                                               *
!  *!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!*

!  *!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!*
!  *                                                               *
!  *      ALL(!)  OUTPUT ARRAYS MUST BE IN 1 - D VECTOR FORM       *
!  *                                                               *
!  *!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!*

!     Purpose.
!     -------

!**   Interface.
!**   ---------
!**   CALL HORIBL(PARIN,KDLON,KDGL,KDGSA,KDGEN,KLOEN,PLATIN,
!**  S            PTSIN,PLSMIN,PTSOUT,PLSMOUT,KLSIM,KBINL,KVEKT,
!**  S            PAROUT,PLAT,PLON,KLEN)
!**
!     PARIN   : INPUT ARRAY
!     KDLON   : FIRST DIM OF INPUT ARRAY
!     KDGL    : SECOND DIM OF INPUT ARRAY
!     KDGSA   : INDEX OF STARTING LATITUDE OF INPUT DATA
!     KDGEN   : INDEX OF TERMINAL LATITUDE OF INPUT DATA
!     KLOEN   : KLOEN IN THE INPUT TRUNCATURE
!     PLATIN  : LAT INPUT ARRAY
!     PTSIN   : SURFACE TEMPERATURE CORRESPONDING TO INPUT  ARRAY
!     PLSMIN  : LAND/SEE MASK OF INPUT ARRAY
!     PTSOUT  : SURFACE TEMPERATURE CORRESPONDING TO OUTPUT ARRAY
!     PLSMOUT : LAND/SEE MASK OF OUTPUT ARRAY
!     KLSIM   : OPTIONS OF LAND/SEE/ICE MASK
!             = 0 ==> no use of l/s/i mask
!             = 1 ==> use of l/s mask
!             = 2 ==> use of l/s/i mask
!     KBINL   : OPTIONS FOR CHOICE OF INTERPOLATION
!             = 0 ==> 12 points interpolation
!             = 1 ==> bilinear interpolation
!             = 2 ==> bilinear interpolotion for precipitation
!     KVEKT   : INTERPOLATION OF EITHER VECTORS OR SCALARS
!             = 0 ==> scalar array
!             = 1 ==> vector array
!     PAROUT  : OUTPUT ARRAY
!     PLAT    : Latitudes of output grid
!     PLON    : Longitudes (in radians) of output grid
!     KLEN    : Length of output vector, to which data are
!               interpolated


!     Author : Patrick Moll
!     Date   : 91-09-23

!     Modifications
!     -------------
!     Radmila Bubnova : Introduction of the 12 point algorithm and
!                       several "pole-points" modifications
!     Date   : 91-12-05
!     J.-F. Geleyn : Change of the algorithm for taking l/s/i mask
!                    into account
!     Date   : 92-05-12
!     Doina Banciu : introduction of special option for the interpolation
!                                             of precipitations
!     Date   : 94-01-20

!--------------------------------------------------------------------


      USE YOMLUN   , ONLY : NULOUT
      USE YOMCST   , ONLY : RPI
      USE YOMPHY1  , ONLY : TMERGL


      REAL PARIN(0:KDLON+2,-1:KDGL+2)
      REAL PTSIN(0:KDLON+2,-1:KDGL+2)
      REAL PLSMIN(0:KDLON+2,-1:KDGL+2)
      REAL PLATIN(KDGSA:KDGEN)
      INTEGER KLOEN(KDGSA:KDGEN)
      REAL PAROUT(KLEN)
      REAL PTSOUT(KLEN)
      REAL PLSMOUT(KLEN)
      REAL PLAT(KLEN)
      REAL PLON(KLEN)

!*    Local arrays

      REAL ZLATIN(-1:KDGL+2)
      INTEGER ILOEN(-1:KDGL+2)
      REAL ZPARIN(0:KDLON+2,-1:KDGL+2)

      WRITE(UNIT=NULOUT,FMT='('' START HORIBL'')')

!*       1. EXPAND GRID-POINTS INPUT ARRAY  BY REPEATING MERIDIANS
!           -----------------------------------------------------------
!*          ILOEN(JGL),1 AND 2 INTO MERIDIANS 0,ILOEN(JGL)+1 AND ILOEN(JGL+2).
!           ------------------------------------------------------------------
!*          ADD ALSO TWO PARALLELS NEAR THE POLES
!           -------------------------------------

      ILONN=0
      ILOSS=0
      IMKIN5=0
      IMKIN6=0
      IMKIN7=0
      IMKIN8=0
      IMKIN9=0
      IMKIN10=0
      IMKIN11=0
      IMKIN12=0
      ZDLONN = 0.
      ZDLOSS = 0.
      ZWXNN  = 0.
      ZWXSS  = 0.
      ZW5 = 0.
      ZW6 = 0.
      ZW7 = 0.
      ZW8 = 0.
      ZW9 = 0.
      ZW10= 0.
      ZW11= 0.
      ZW12= 0.
      ZWLSI5 = 0.
      ZWLSI6 = 0.
      ZWLSI7 = 0.
      ZWLSI8 = 0.
      ZWLSI9 = 0.
      ZWLSI10= 0.
      ZWLSI11= 0.
      ZWLSI12= 0.
      ZWLSI13= 0.
      ZWLSI14= 0.
      ZWLSI15= 0.
      ZWLSI16= 0.
      ZWLSI17= 0.

!*   1.1 EXTRA MERIDIANS - EXTRA PARALLELS

      DO JGL  = 1,KDGL
        ZLATIN(JGL) = ASIN(PLATIN(JGL))
        ILOEN(JGL)  = KLOEN(JGL)
      ENDDO

      ZLATIN(-1)  = RPI - ZLATIN(2)
      ZLATIN(0)   = RPI - ZLATIN(1)
      ZLATIN(KDGL+1)  = - RPI - ZLATIN(KDGL)
      ZLATIN(KDGL+2)  = - RPI - ZLATIN(KDGL-1)

      ILOEN(-1)  =  ILOEN(2)
      ILOEN(0)   =  ILOEN(1)
      ILOEN(KDGL+1)  = ILOEN(KDGL)
      ILOEN(KDGL+2)  = ILOEN(KDGL-1)

      DO JGL  = 1,KDGL
        PARIN(0,JGL) = PARIN(ILOEN(JGL),JGL)
        PARIN(ILOEN(JGL)+1,JGL) = PARIN(1,JGL)
        PARIN(ILOEN(JGL)+2,JGL) = PARIN(2,JGL)
        PTSIN(0,JGL) = PTSIN(ILOEN(JGL),JGL)
        PTSIN(ILOEN(JGL)+1,JGL) = PTSIN(1,JGL)
        PTSIN(ILOEN(JGL)+2,JGL) = PTSIN(2,JGL)
        PLSMIN(0,JGL) = PLSMIN(ILOEN(JGL),JGL)
        PLSMIN(ILOEN(JGL)+1,JGL) = PLSMIN(1,JGL)
        PLSMIN(ILOEN(JGL)+2,JGL) = PLSMIN(2,JGL)

      ENDDO

!*    1.2     COMPUTATION OF VALUES FOR PARALLELS -1, 0, KDGL+1
!             AND KDGL+2   (WITH SYMETRISATION AND CHANGE OF
!             SIGN FOR VECTOR VARIABLES)

      IF(KVEKT.EQ.0) THEN

        IMIDDLE = ILOEN(1)/2
        DO JLON = 0,IMIDDLE
          ISYM = JLON + IMIDDLE
          PARIN(JLON,0)  = PARIN(ISYM,1)
          PTSIN(JLON,0)  = PTSIN(ISYM,1)
          PLSMIN(JLON,0)  = PLSMIN(ISYM,1)
        ENDDO
        DO JLON = IMIDDLE+1,ILOEN(1)+2
          ISYM = JLON -IMIDDLE
          PARIN(JLON,0)  = PARIN(ISYM,1)
          PTSIN(JLON,0)  = PTSIN(ISYM,1)
          PLSMIN(JLON,0) = PLSMIN(ISYM,1)
        ENDDO

        IMIDDLE = ILOEN(2)/2
        DO JLON = 0,IMIDDLE
          ISYM = JLON + IMIDDLE
          PARIN(JLON,-1) = PARIN(ISYM,2)
          PTSIN(JLON,-1) = PTSIN(ISYM,2)
          PLSMIN(JLON,-1)= PLSMIN(ISYM,2)
        ENDDO
        DO JLON = IMIDDLE+1,ILOEN(2)+2
          ISYM = JLON -IMIDDLE
          PARIN(JLON,-1) = PARIN(ISYM,2)
          PTSIN(JLON,-1) = PTSIN(ISYM,2)
          PLSMIN(JLON,-1)= PLSMIN(ISYM,2)
        ENDDO

        IMIDDLE = ILOEN(KDGL)/2
        DO JLON = 0,IMIDDLE
          ISYM = JLON + IMIDDLE
          PARIN(JLON,KDGL+1) = PARIN(ISYM,KDGL)
          PTSIN(JLON,KDGL+1) = PTSIN(ISYM,KDGL)
          PLSMIN(JLON,KDGL+1)= PLSMIN(ISYM,KDGL)
        ENDDO
        DO JLON = IMIDDLE+1,ILOEN(KDGL)+2
          ISYM = JLON -IMIDDLE
          PARIN(JLON,KDGL+1) = PARIN(ISYM,KDGL)
          PTSIN(JLON,KDGL+1) = PTSIN(ISYM,KDGL)
          PLSMIN(JLON,KDGL+1)= PLSMIN(ISYM,KDGL)
        ENDDO

        IMIDDLE = ILOEN(KDGL-1)/2
        DO JLON = 0,IMIDDLE
          ISYM = JLON + IMIDDLE
          PARIN(JLON,KDGL+2) = PARIN(ISYM,KDGL-1)
          PTSIN(JLON,KDGL+2) = PTSIN(ISYM,KDGL-1)
          PLSMIN(JLON,KDGL+2)= PLSMIN(ISYM,KDGL-1)
        ENDDO
        DO JLON = IMIDDLE+1,ILOEN(KDGL-1)+2
          ISYM = JLON -IMIDDLE
          PARIN(JLON,KDGL+2) = PARIN(ISYM,KDGL-1)
          PTSIN(JLON,KDGL+2) = PTSIN(ISYM,KDGL-1)
          PLSMIN(JLON,KDGL+2)= PLSMIN(ISYM,KDGL-1)
        ENDDO

      ELSE

        IMIDDLE = ILOEN(1)/2
        DO JLON = 0,IMIDDLE
          ISYM = JLON + IMIDDLE
          PARIN(JLON,0)  = - PARIN(ISYM,1)
          PTSIN(JLON,0)  =   PTSIN(ISYM,1)
          PLSMIN(JLON,0) =   PLSMIN(ISYM,1)
        ENDDO
        DO JLON = IMIDDLE+1,ILOEN(1)+2
          ISYM = JLON -IMIDDLE
          PARIN(JLON,0)  = - PARIN(ISYM,1)
          PTSIN(JLON,0)  =   PTSIN(ISYM,1)
          PLSMIN(JLON,0) =   PLSMIN(ISYM,1)
        ENDDO

        IMIDDLE = ILOEN(2)/2
        DO JLON = 0,IMIDDLE
          ISYM = JLON + IMIDDLE
          PARIN(JLON,-1) = - PARIN(ISYM,2)
          PTSIN(JLON,-1) =   PTSIN(ISYM,2)
          PLSMIN(JLON,-1)=   PLSMIN(ISYM,2)
        ENDDO
        DO JLON = IMIDDLE+1,ILOEN(2)+2
          ISYM = JLON -IMIDDLE
          PARIN(JLON,-1) = - PARIN(ISYM,2)
          PTSIN(JLON,-1) =   PTSIN(ISYM,2)
          PLSMIN(JLON,-1)=   PLSMIN(ISYM,2)
        ENDDO

        IMIDDLE = ILOEN(KDGL)/2
        DO JLON = 0,IMIDDLE
          ISYM = JLON + IMIDDLE
          PARIN(JLON,KDGL+1) = - PARIN(ISYM,KDGL)
          PTSIN(JLON,KDGL+1) =   PTSIN(ISYM,KDGL)
          PLSMIN(JLON,KDGL+1)=   PLSMIN(ISYM,KDGL)
        ENDDO
        DO JLON = IMIDDLE+1,ILOEN(KDGL)+2
          ISYM = JLON -IMIDDLE
          PARIN(JLON,KDGL+1) = - PARIN(ISYM,KDGL)
          PTSIN(JLON,KDGL+1) =   PTSIN(ISYM,KDGL)
          PLSMIN(JLON,KDGL+1)=   PLSMIN(ISYM,KDGL)
        ENDDO

        IMIDDLE = ILOEN(KDGL-1)/2
        DO JLON = 0,IMIDDLE
          ISYM = JLON + IMIDDLE
          PARIN(JLON,KDGL+2) = - PARIN(ISYM,KDGL-1)
          PTSIN(JLON,KDGL+2) =   PTSIN(ISYM,KDGL-1)
          PLSMIN(JLON,KDGL+2)=   PLSMIN(ISYM,KDGL-1)
        ENDDO
        DO JLON = IMIDDLE+1,ILOEN(KDGL-1)+2
          ISYM = JLON -IMIDDLE
          PARIN(JLON,KDGL+2) = - PARIN(ISYM,KDGL-1)
          PTSIN(JLON,KDGL+2) =   PTSIN(ISYM,KDGL-1)
          PLSMIN(JLON,KDGL+2)=   PLSMIN(ISYM,KDGL-1)
        ENDDO

      ENDIF

      IF(KBINL.EQ.2) THEN
        DO JD2 = -1,KDGL+2
          DO JD1 = 0,KDLON+2
            ZPARIN(JD1,JD2) = PARIN(JD1,JD2)
          ENDDO
        ENDDO
      ENDIF


!*       2. LOOP OVER ALL OUTPUT GRID NETWORK
!           ---------------------------------


      ZEPSIL=1.E-5

      DO JLEN = 1,KLEN

        ZLAO = PLAT(JLEN)
        ZLOO = PLON(JLEN)

!*       2.1. LOCATE FIRST LATITUDE ROW NUMBER (ILA) TO THE NORTH
!*            OF ZLAO, AND THE TWO LONGITUDE POINT NUMBERS IMMEDIATELY
!*            TO THE WEST (ILON AND ILOS).


        ILA = ISRCHFLT(KDGL+1,ZLATIN(1),1,ZLAO) - 1

        IF(ZLOO.LT.0.) ZLOO = ZLOO + 2.*RPI
        IF(ZLOO.GT.2.*RPI) ZLOO = ZLOO - 2.*RPI
        ZDLON = 2.*RPI/ILOEN(ILA)
        ZDLOS = 2.*RPI/ILOEN(ILA+1)
        ILON  = INT(ZLOO/ZDLON) + 1
        ILON  = MIN(ILON,ILOEN(ILA))
        ILOS  = INT(ZLOO/ZDLOS) + 1
        ILOS  = MIN(ILOS,ILOEN(ILA+1))

        IF(KBINL.EQ.0.OR.KBINL.EQ.2) THEN

          ZDLONN = 2.*RPI/ILOEN(ILA-1)
          ZDLOSS = 2.*RPI/ILOEN(ILA+2)
          ILONN  = INT(ZLOO/ZDLONN) + 1
          ILONN  = MIN(ILONN,ILOEN(ILA-1))
          ILOSS  = INT(ZLOO/ZDLOSS) + 1
          ILOSS  = MIN(ILOSS,ILOEN(ILA+2))

        ENDIF

!*       2.2. LAND - SEA - ICE MASK.


        ZWLSI1=1.
        ZWLSI2=1.
        ZWLSI3=1.
        ZWLSI4=1.

        IF(KBINL.EQ.0) THEN

          ZWLSI5=1.
          ZWLSI6=1.
          ZWLSI7=1.
          ZWLSI8=1.
          ZWLSI9=1.
          ZWLSI10=1.
          ZWLSI11=1.
          ZWLSI12=1.

        ENDIF

        IF ( KLSIM .NE. 0 ) THEN
          IMKOUT=NINT(PLSMOUT(JLEN))
          IF(IMKOUT.EQ.0)THEN
            IMKOUT=1
            IF(PTSOUT(JLEN).LE.TMERGL.AND.KLSIM.EQ.2) IMKOUT=2
          ELSE
            IMKOUT=3
          ENDIF

          IMKIN1=NINT(PLSMIN(ILON,ILA))
          IF(IMKIN1.EQ.0)THEN
            IMKIN1=1
            IF(PTSIN(ILON,ILA).LE.TMERGL.AND.KLSIM.EQ.2) IMKIN1=2
          ELSE
            IMKIN1=3
          ENDIF

          IMKIN2=NINT(PLSMIN(ILON+1,ILA))
          IF(IMKIN2.EQ.0)THEN
            IMKIN2=1
            IF(PTSIN(ILON+1,ILA).LE.TMERGL.AND.KLSIM.EQ.2) IMKIN2=2
          ELSE
            IMKIN2=3
          ENDIF

          IMKIN3=NINT(PLSMIN(ILOS,ILA+1))
          IF(IMKIN3.EQ.0)THEN
            IMKIN3=1
            IF(PTSIN(ILOS,ILA+1).LE.TMERGL.AND.KLSIM.EQ.2) IMKIN3=2
          ELSE
            IMKIN3=3
          ENDIF

          IMKIN4=NINT(PLSMIN(ILOS+1,ILA+1))
          IF(IMKIN4.EQ.0)THEN
            IMKIN4=1
            IF(PTSIN(ILOS+1,ILA+1).LE.TMERGL.AND.KLSIM.EQ.2) IMKIN4=2
          ELSE
            IMKIN4=3
          ENDIF

          IF(KBINL.EQ.0) THEN

            IMKIN5=NINT(PLSMIN(ILONN,ILA-1))
            IF(IMKIN5.EQ.0)THEN
              IMKIN5=1
              IF(PTSIN(ILONN,ILA-1).LE.TMERGL.AND.KLSIM.EQ.2) IMKIN5=2
            ELSE
              IMKIN5=3
            ENDIF

            IMKIN6=NINT(PLSMIN(ILONN+1,ILA-1))
            IF(IMKIN6.EQ.0)THEN
              IMKIN6=1
              IF(PTSIN(ILONN+1,ILA-1).LE.TMERGL.AND.
     &         KLSIM.EQ.2) IMKIN6=2
            ELSE
              IMKIN6=3
            ENDIF

            IMKIN7=NINT(PLSMIN(ILON-1,ILA))
            IF(IMKIN7.EQ.0)THEN
              IMKIN7=1
              IF(PTSIN(ILON-1,ILA).LE.TMERGL.AND.KLSIM.EQ.2) IMKIN7=2
            ELSE
              IMKIN7=3
            ENDIF

            IMKIN8=NINT(PLSMIN(ILON+2,ILA))
            IF(IMKIN8.EQ.0)THEN
              IMKIN8=1
              IF(PTSIN(ILON+2,ILA).LE.TMERGL.AND.KLSIM.EQ.2) IMKIN8=2
            ELSE
              IMKIN8=3
            ENDIF

            IMKIN9=NINT(PLSMIN(ILOS-1,ILA+1))
            IF(IMKIN9.EQ.0)THEN
              IMKIN9=1
              IF(PTSIN(ILOS-1,ILA+1).LE.TMERGL.AND.KLSIM.EQ.2) IMKIN9=2
            ELSE
              IMKIN9=3
            ENDIF

            IMKIN10=NINT(PLSMIN(ILOS+2,ILA+1))
            IF(IMKIN10.EQ.0)THEN
              IMKIN10=1
              IF(PTSIN(ILOS+2,ILA+1).LE.TMERGL.AND.
     &         KLSIM.EQ.2) IMKIN10=2
            ELSE
              IMKIN10=3
            ENDIF

            IMKIN11=NINT(PLSMIN(ILOSS,ILA+2))
            IF(IMKIN11.EQ.0)THEN
              IMKIN11=1
              IF(PTSIN(ILOSS,ILA+2).LE.TMERGL.AND.
     &         KLSIM.EQ.2) IMKIN11=2
            ELSE
              IMKIN11=3
            ENDIF

            IMKIN12=NINT(PLSMIN(ILOSS+1,ILA+2))
            IF(IMKIN12.EQ.0)THEN
              IMKIN12=1
              IF(PTSIN(ILOSS+1,ILA+2).LE.TMERGL.AND.
     &         KLSIM.EQ.2) IMKIN12=2
            ELSE
              IMKIN12=3
            ENDIF

          ENDIF

          IF(IMKIN1.NE.IMKOUT) ZWLSI1=0.
          IF(IMKIN2.NE.IMKOUT) ZWLSI2=0.
          IF(IMKIN3.NE.IMKOUT) ZWLSI3=0.
          IF(IMKIN4.NE.IMKOUT) ZWLSI4=0.

          IF(KBINL.EQ.0) THEN

            IF(IMKIN5.NE.IMKOUT) ZWLSI5=0.
            IF(IMKIN6.NE.IMKOUT) ZWLSI6=0.
            IF(IMKIN7.NE.IMKOUT) ZWLSI7=0.
            IF(IMKIN8.NE.IMKOUT) ZWLSI8=0.
            IF(IMKIN9.NE.IMKOUT) ZWLSI9=0.
            IF(IMKIN10.NE.IMKOUT) ZWLSI10=0.
            IF(IMKIN11.NE.IMKOUT) ZWLSI11=0.
            IF(IMKIN12.NE.IMKOUT) ZWLSI12=0.

          ENDIF

        ENDIF

        IF(KBINL.EQ.1.OR.KBINL.EQ.2) THEN
          ZWLSI14=MIN(ZWLSI1+ZWLSI2,1.)
          ZWLSI15=MIN(ZWLSI3+ZWLSI4,1.)
          ZWLSI17=MIN(ZWLSI14+ZWLSI15,1.)
        ELSE
          ZWLSI13=MIN(ZWLSI5+ZWLSI6,1.)
          ZWLSI14=MIN(ZWLSI7+ZWLSI1+ZWLSI2+ZWLSI8,1.)
          ZWLSI15=MIN(ZWLSI9+ZWLSI3+ZWLSI4+ZWLSI10,1.)
          ZWLSI16=MIN(ZWLSI11+ZWLSI12,1.)
          ZWLSI17=MIN(ZWLSI13+ZWLSI14+ZWLSI15+ZWLSI16,1.)
        ENDIF

        IF(KBINL.EQ.1.OR.KBINL.EQ.2) THEN
          ZWLSI1=1.-INT(ZWLSI14+ZEPSIL)*(1.-ZWLSI1)
          ZWLSI2=1.-INT(ZWLSI14+ZEPSIL)*(1.-ZWLSI2)
          ZWLSI3=1.-INT(ZWLSI15+ZEPSIL)*(1.-ZWLSI3)
          ZWLSI4=1.-INT(ZWLSI15+ZEPSIL)*(1.-ZWLSI4)

          ZWLSI14=1.-INT(ZWLSI17+ZEPSIL)*(1.-ZWLSI14)
          ZWLSI15=1.-INT(ZWLSI17+ZEPSIL)*(1.-ZWLSI15)
        ELSE
          ZWLSI1=1.-INT(ZWLSI14+ZEPSIL)*(1.-ZWLSI1)
          ZWLSI2=1.-INT(ZWLSI14+ZEPSIL)*(1.-ZWLSI2)
          ZWLSI3=1.-INT(ZWLSI15+ZEPSIL)*(1.-ZWLSI3)
          ZWLSI4=1.-INT(ZWLSI15+ZEPSIL)*(1.-ZWLSI4)
          ZWLSI5=1.-INT(ZWLSI13+ZEPSIL)*(1.-ZWLSI5)
          ZWLSI6=1.-INT(ZWLSI13+ZEPSIL)*(1.-ZWLSI6)
          ZWLSI7=1.-INT(ZWLSI14+ZEPSIL)*(1.-ZWLSI7)
          ZWLSI8=1.-INT(ZWLSI14+ZEPSIL)*(1.-ZWLSI8)
          ZWLSI9=1.-INT(ZWLSI15+ZEPSIL)*(1.-ZWLSI9)
          ZWLSI10=1.-INT(ZWLSI15+ZEPSIL)*(1.-ZWLSI10)
          ZWLSI11=1.-INT(ZWLSI16+ZEPSIL)*(1.-ZWLSI11)
          ZWLSI12=1.-INT(ZWLSI16+ZEPSIL)*(1.-ZWLSI12)

          ZWLSI13=1.-INT(ZWLSI17+ZEPSIL)*(1.-ZWLSI13)
          ZWLSI14=1.-INT(ZWLSI17+ZEPSIL)*(1.-ZWLSI14)
          ZWLSI15=1.-INT(ZWLSI17+ZEPSIL)*(1.-ZWLSI15)
          ZWLSI16=1.-INT(ZWLSI17+ZEPSIL)*(1.-ZWLSI16)
        ENDIF

!*       2.3. COMPUTE RELATIVE DISTANCES.

        ZDXN = ZLOO/ZDLON + 1. - ILON
        ZDXS = ZLOO/ZDLOS + 1. - ILOS

!**** ! ZDY is at first computation absolute, divided later.

        ZDY  = ZLAO - ZLATIN(ILA)


!*       2.4. COMPUTE THE WEIGHTS OF NEAREST POINTS.

        IF(KBINL.EQ.0) THEN

          ZDXNN = ZLOO/ZDLONN + 1. - ILONN
          ZDXSS = ZLOO/ZDLOSS + 1. - ILOSS
          ZDY10 = ZLATIN(ILA)-ZLATIN(ILA-1)
          ZDY21 = ZLATIN(ILA+1)-ZLATIN(ILA)
          ZDY32 = ZLATIN(ILA+2)-ZLATIN(ILA+1)

!*       2.4.1 L - polynom in x- direction; nothern parallel

!        ZWXN3 = ZWLSI8*((1.+ZWLSI7*(ZDXN+1.-1.))*(1.+ZWLSI1*(ZDXN
!    S          -1.))*(1.+ZWLSI2*(ZDXN-1.-1.)))/((1.+ZWLSI7*(3.
!    S          -1.))*(1.+ZWLSI1*(2.-1.))*(1.
!    S          +ZWLSI2*(1.-1.)))
          ZWXN3 = ZWLSI8*((1.+ZWLSI7*ZDXN)*(1.+ZWLSI1*(ZDXN-1.))
     &     *(1.+ZWLSI2*(ZDXN-2.)))/((1.+2.*ZWLSI7)*(1.+ZWLSI1))

!        ZWXN2 = ZWLSI2*((1.+ZWLSI7*(ZDXN+1.-1.))*(1.+ZWLSI1*(ZDXN
!    S          -1.))*(1.+ZWLSI8*(ZDXN-2.-1.)))/((1.+ZWLSI7
!    S          *(2.-1.))*(1.+ZWLSI1*(1.-1.))*(1.+ZWLSI8
!    S          *(-1.-1.)))
          ZWXN2 = ZWLSI2*((1.+ZWLSI7*ZDXN)*(1.+ZWLSI1*(ZDXN-1.))
     &     *(1.+ZWLSI8*(ZDXN-3.)))/((1.+ZWLSI7)*(1.-2.*ZWLSI8))

!        ZWXN1 = ZWLSI1*((1.+ZWLSI7*(ZDXN+1.-1.))*(1.+ZWLSI2*(ZDXN
!    S          -1.-1.))*(1.+ZWLSI8*(ZDXN-2.-1.)))/((1.
!    S          +ZWLSI7*(1.-1.))*(1.+ZWLSI2*(-1.-1.))*(1.
!    S          +ZWLSI8*(-2.-1.)))
          ZWXN1 = ZWLSI1*((1.+ZWLSI7*ZDXN)*(1.+ZWLSI2*(ZDXN-2.))
     &     *(1.+ZWLSI8*(ZDXN-3.)))/((1.-2.*ZWLSI2)*(1.-3.*ZWLSI8))

!        ZWXN0 = ZWLSI7*((1.+ZWLSI1*(ZDXN-1.))*(1.+ZWLSI2*(ZDXN-1.
!    S          -1.))*(1.+ZWLSI8*(ZDXN-2.-1.)))/((1.+ZWLSI1
!    S          *(-1.-1.))*(1.+ZWLSI2*(-2.-1.))*(1.
!    S          +ZWLSI8*(-3.-1.)))
          ZWXN0 = 1.-ZWXN1-ZWXN2-ZWXN3

!*       2.4.2 L - polynom in x- direction; southern parallel

!        ZWXS3 = ZWLSI10*((1.+ZWLSI9*(ZDXS+1.-1.))*(1.+ZWLSI3*(ZDXS
!    S          -1.))*(1.+ZWLSI4*(ZDXS-1.-1.)))/((1.+ZWLSI9*(3.
!    S          -1.))*(1.+ZWLSI3*(2.-1.))*(1.
!    S          +ZWLSI4*(1.-1.)))
          ZWXS3 = ZWLSI10*((1.+ZWLSI9*ZDXS)*(1.+ZWLSI3*(ZDXS-1.))
     &     *(1.+ZWLSI4*(ZDXS-2.)))/((1.+2.*ZWLSI9)*(1.+ZWLSI3))

!        ZWXS2 = ZWLSI4*((1.+ZWLSI9*(ZDXS+1.-1.))*(1.+ZWLSI3*(ZDXS
!    S          -1.))*(1.+ZWLSI10*(ZDXS-2.-1.)))/((1.+ZWLSI9
!    S          *(2.-1.))*(1.+ZWLSI3*(1.-1.))*(1.+ZWLSI10
!    S          *(-1.-1.)))
          ZWXS2 = ZWLSI4*((1.+ZWLSI9*ZDXS)*(1.+ZWLSI3*(ZDXS-1.))
     &     *(1.+ZWLSI10*(ZDXS-3.)))/((1.+ZWLSI9)*(1.-2.*ZWLSI10))

!        ZWXS1 = ZWLSI3*((1.+ZWLSI9*(ZDXS+1.-1.))*(1.+ZWLSI4*(ZDXS
!    S          -1.-1.))*(1.+ZWLSI10*(ZDXS-2.-1.)))/((1.
!    S          +ZWLSI9*(1.-1.))*(1.+ZWLSI4*(-1.-1.))*(1.
!    S          +ZWLSI10*(-2.-1.)))
          ZWXS1 = ZWLSI3*((1.+ZWLSI9*ZDXS)*(1.+ZWLSI4*(ZDXS-2.))
     &     *(1.+ZWLSI10*(ZDXS-3.)))/((1.-2.*ZWLSI4)*(1.-3.
     &     *ZWLSI10))

!        ZWXS0 = ZWLSI9*((1.+ZWLSI3*(ZDXS-1.))*(1.+ZWLSI4*(ZDXS-1.
!    S          -1.))*(1.+ZWLSI10*(ZDXS-2.-1.)))/((1.+ZWLSI3
!    S          *(-1.-1.))*(1.+ZWLSI4*(-2.-1.))*(1.
!    S          +ZWLSI10*(-3.-1.)))
          ZWXS0 = 1.-ZWXS1-ZWXS2-ZWXS3

!*       2.4.3 L - polynom in y- direction

          ZWY3 = ZWLSI16*((1.+ZWLSI13*(ZDY+ZDY10-1.))*(1.+ZWLSI14*(ZDY
     &     -1.))*(1.+ZWLSI15*(ZDY-ZDY21-1.)))/((1.+ZWLSI13*(ZDY10
     &     +ZDY21+ZDY32-1.))*(1.+ZWLSI14*(ZDY21+ZDY32-1.))*(1.
     &     +ZWLSI15*(ZDY32-1.)))

          ZWY2 = ZWLSI15*((1.+ZWLSI13*(ZDY+ZDY10-1.))*(1.+ZWLSI14*(ZDY
     &     -1.))*(1.+ZWLSI16*(ZDY-ZDY21-ZDY32-1.)))/((1.+ZWLSI13
     &     *(ZDY10+ZDY21-1.))*(1.+ZWLSI14*(ZDY21-1.))*(1.+ZWLSI16
     &     *(-ZDY32-1.)))

          ZWY1 = ZWLSI14*((1.+ZWLSI13*(ZDY+ZDY10-1.))*(1.+ZWLSI15*(ZDY
     &     -ZDY21-1.))*(1.+ZWLSI16*(ZDY-ZDY21-ZDY32-1.)))/((1.
     &     +ZWLSI13*(ZDY10-1.))*(1.+ZWLSI15*(-ZDY21-1.))*(1.
     &     +ZWLSI16*(-ZDY21-ZDY32-1.)))

!        ZWY0 = ZWLSI13*((1.+ZWLSI14*(ZDY-1.))*(1.+ZWLSI15*(ZDY-ZDY21
!    S          -1.))*(1.+ZWLSI16*(ZDY-ZDY21-ZDY32-1.)))/((1.+ZWLSI14
!    S          *(-ZDY10-1.))*(1.+ZWLSI15*(-ZDY10-ZDY21-1.))*(1.
!    S          +ZWLSI16*(-ZDY10-ZDY21-ZDY32-1.)))
          ZWY0 = 1.-ZWY1-ZWY2-ZWY3

!*       2.4.4 linear parts for extreme rows

!        ZWXNN=ZWLSI6*(1.+ZWLSI5*(ZDXNN-1.))/(1.+ZWLSI5*(1.-1.))
          ZWXNN=ZWLSI6*(1.+ZWLSI5*(ZDXNN-1.))

!        ZCXNN=ZWLSI5*(1.+ZWLSI6*(ZDXNN-1.-1.))/(1.+ZWLSI6*(-1.-1.))
          ZCXNN=1.-ZWXNN

!        ZWXSS=ZWLSI12*(1.+ZWLSI11*(ZDXSS-1.))/(1.+ZWLSI11*(1.-1.))
          ZWXSS=ZWLSI12*(1.+ZWLSI11*(ZDXSS-1.))

!        ZCXSS=ZWLSI11*(1.+ZWLSI12*(ZDXSS-1.-1.))/(1.+ZWLSI12*(-1.-1.))
          ZCXSS=1.-ZWXSS

!*       2.4.5 Weights for 12 points first, for 4 points otherwise.

!    ******************************************************************

!                       * Numbering of points *
!                       -----------------------

!                              5       6

!                      7       1       2       8

!                      9       3       4      10

!                             11      12

!    ******************************************************************

          ZW1  = ZWXN1*ZWY1
          ZW2  = ZWXN2*ZWY1
          ZW3  = ZWXS1*ZWY2
          ZW4  = ZWXS2*ZWY2
          ZW5  = ZCXNN*ZWY0
          ZW6  = ZWXNN*ZWY0
          ZW7  = ZWXN0*ZWY1
          ZW8  = ZWXN3*ZWY1
          ZW9  = ZWXS0*ZWY2
          ZW10 = ZWXS3*ZWY2
          ZW11 = ZCXSS*ZWY3
          ZW12 = ZWXSS*ZWY3

        ELSE
          ZDY=ZDY/(ZLATIN(ILA+1)-ZLATIN(ILA))

!        ZWY=ZWLSI15*(1.+ZWLSI14*(ZDY-1.))/(1.+ZWLSI14*(1.-1.))
          ZWY=ZWLSI15*(1.+ZWLSI14*(ZDY-1.))

!        ZCY=ZWLSI14*(1.+ZWLSI15*(ZDY-1.-1.))/(1.+ZWLSI15*(-1.-1.))
          ZCY=1.-ZWY

!        ZWXN=ZWLSI2*(1.+ZWLSI1*(ZDXN-1.))/(1.+ZWLSI1*(1.-1.))
          ZWXN=ZWLSI2*(1.+ZWLSI1*(ZDXN-1.))

!        ZCXN=ZWLSI1*(1.+ZWLSI2*(ZDXN-1.-1.))/(1.+ZWLSI2*(-1.-1.))
          ZCXN=1.-ZWXN

!        ZWXS=ZWLSI4*(1.+ZWLSI3*(ZDXS-1.))/(1.+ZWLSI3*(1.-1.))
          ZWXS=ZWLSI4*(1.+ZWLSI3*(ZDXS-1.))

!        ZCXS=ZWLSI3*(1.+ZWLSI4*(ZDXS-1.-1.))/(1.+ZWLSI4*(-1.-1.))
          ZCXS=1.-ZWXS

          ZW1  = ZCXN*ZCY
          ZW2  = ZWXN*ZCY
          ZW3  = ZCXS*ZWY
          ZW4  = ZWXS*ZWY

        ENDIF

        IF(KBINL.EQ.2) THEN

          IF(ZPARIN(ILON,ILA).LE.0.) THEN
            PARIN(ILON,ILA) = -MAX(ZPARIN(ILON-1,ILA),ZPARIN(ILON+1,
     &       ILA)
     &       ,ZPARIN(ILONN,ILA-1),ZPARIN(ILOS,ILA+1))
          ENDIF
          IF(ZPARIN(ILON+1,ILA).LE.0.) THEN
            PARIN(ILON+1,ILA) = -MAX(ZPARIN(ILON,ILA),ZPARIN(ILOS+1,
     &       ILA+1)
     &       ,ZPARIN(ILONN+1,ILA-1),ZPARIN(ILON+2,ILA))
          ENDIF
          IF(ZPARIN(ILOS,ILA+1).LE.0.) THEN
            PARIN(ILOS,ILA+1) = -MAX(ZPARIN(ILON,ILA),ZPARIN(ILOSS,
     &       ILA+2)
     &       ,ZPARIN(ILOS-1,ILA+1),ZPARIN(ILOS+1,ILA+1))
          ENDIF
          IF(ZPARIN(ILOS+1,ILA+1).LE.0.) THEN
            PARIN(ILOS+1,ILA+1) = -MAX(ZPARIN(ILON+1,ILA)
     &       ,ZPARIN(ILOSS+1,ILA+2)
     &       ,ZPARIN(ILOS,ILA+1),ZPARIN(ILOS+2,ILA+1))
          ENDIF
        ENDIF

        IF(KBINL.EQ.1.OR.KBINL.EQ.2) THEN

          PAROUT(JLEN)      = ( ZW1*PARIN(ILON,ILA)
     &     +   ZW2*PARIN(ILON+1,ILA)
     &     +   ZW3*PARIN(ILOS,ILA+1)
     &     +   ZW4*PARIN(ILOS+1,ILA+1) )

        ELSE

          PAROUT(JLEN)      = ( ZW1*PARIN(ILON,ILA)
     &     +   ZW2*PARIN(ILON+1,ILA)
     &     +   ZW3*PARIN(ILOS,ILA+1)
     &     +   ZW4*PARIN(ILOS+1,ILA+1)
     &     +   ZW5*PARIN(ILONN,ILA-1)
     &     +   ZW6*PARIN(ILONN+1,ILA-1)
     &     +   ZW7*PARIN(ILON-1,ILA)
     &     +   ZW8*PARIN(ILON+2,ILA)
     &     +   ZW9*PARIN(ILOS-1,ILA+1)
     &     +   ZW10*PARIN(ILOS+2,ILA+1)
     &     +   ZW11*PARIN(ILOSS,ILA+2)
     &     +   ZW12*PARIN(ILOSS+1,ILA+2) )

        ENDIF

      ENDDO

      RETURN
      END SUBROUTINE HORIBL
