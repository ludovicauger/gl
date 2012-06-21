      SUBROUTINE SUEHOW(PI,PTMERGL,KLOEN,KDLSM,KDGL,PTSIN,PLSMIN,
     &                 PTSOUT,PLSMOUT,KLSIM,KBINL,PLAT,PLON,KLEN,PWXX,
     &                 KLA,KLON,KLONN,KLOS,KLOSS,KDGSA,KDGEN,
     &                 PDELX,PDELY,KDLUN,KDLUX,KDGUN,KDGUX,CDFMT)

!**** *SUEHOW* - Compute the weights of nearest points.
!****
!****            Possibility to use the land/see/ice mask


!     Purpose. Compute weight  and position of nearest points
!     -------
!              for horizontal interpolation.

!**   Interface.
!**   ---------
!**
!**         CALL SUEHOW(PI,PTMERGL,KLOEN,KDLSM,KDGL,PTSIN,PLSMIN,
!**  S                 PTSOUT,PLSMOUT,KLSIM,KBINL,PLAT,PLON,KLEN,PWXX,
!**  S                 KLA,KLON,KLONN,KLOS,KLOSS,KDGSA,KDGEN,
!**  S                 PDELX,PDELY,KDLUN,KDLUX,KDGUN,KDGUX)
!**
!     PI      : PI CONSTANT VALUE
!     PTMERGL : MELTING TEMPERATURE OF FLOATING ICE
!     KLOEN   : KLOEN IN THE INPUT TRUNCATURE INCLUDING EXTRA COLUMNS
!     KDLSM   : FIRST UPPER DIMENSION OF INPUT ARRAY
!     KDGL    : ACTUAL NUMBER OF ROWS      IN INPUT ARRAY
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
!     PLAT    : Y COORDINATES OF OUTPUT GRID
!     PLON    : X COORDINATES OF OUTPUT GRID
!     KLEN    : LENGTH OF OUTPUT VECTOR, TO WHICH DATA ARE
!               INTERPOLATED
!     PWXX    : WEIGTH  ARRAY
!     KLA     : FIRST SOUTH ROW VECTOR
!     KLON    : COLUMN POINT NUMBER IMMEDIATELY TO THE SOUTH-WEST
!     KLONN   : COLUMN NEAREST POINT NUMBER IMMEDIATELY TO THE
!               SOUTH OF KLON
!     KLOS    : COLUMN    POINT NUMBER IMMEDIATELY TO THE NORTH-WEST
!     KLOSS   : COLUMN NEAREST POINT NUMBER IMMEDIATELY TO THE
!               NORTH OF KLOS
!     KDGSA   : SECOND LOWER DIMENSION OF INPUT ARRAY
!     KDGEN   : SECOND UPPER DIMENSION OF INPUT ARRAY

!     PDELX   : ALADIN GRID DISTANCE IN X DIRECTION
!     PDELY   : ALADIN GRID DISTANCE IN Y DIRECTION

!     KDLUN   : FIRST COLUMN INDEX OF C+I ZONE
!     KDLUX   : LAST  COLUMN INDEX OF C+I ZONE
!     KDGUN   : FIRST ROW    INDEX OF C+I ZONE
!     KDGUX   : LAST  ROW    INDEX OF C+I ZONE

!     CDFMT   : TYPE OF OUTPUT DOMAIN


!     Author : g radnoti /based on SUHOW/
!     Date   : 95-01-24

!     Modifications
!     -------------
!     Modified : R. El Khatib and M. Elabed 95-12-22 (no use of any extension zone)

!--------------------------------------------------------------------


      REAL PI
      REAL PTMERGL
      REAL ZYIN(KDGSA:KDGEN)
      REAL ZXIN(0:KDLSM)
      REAL PTSIN(0:KDLSM,KDGSA:KDGEN)
      REAL PLSMIN(0:KDLSM,KDGSA:KDGEN)
      REAL PTSOUT(KLEN)
      REAL PLSMOUT(KLEN)
      REAL PLAT(KLEN)
      REAL PLON(KLEN)
      REAL PWXX(KLEN,1:12)
      INTEGER KLOEN(KDGSA:KDGEN)
      INTEGER KLA(KLEN)
      INTEGER KLON(KLEN)
      INTEGER KLONN(KLEN)
      INTEGER KLOS(KLEN)
      INTEGER KLOSS(KLEN)
      CHARACTER*5 CDFMT

!*    Local arrays


      DO JY=KDGSA,KDGEN
        ZYIN(JY) = PDELY*REAL(JY-KDGUN)
      ENDDO
      DO JX=0,KDLSM
        ZXIN(JX)=PDELX*REAL(JX-KDLUN)
      ENDDO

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

!*       1. LOOP OVER ALL OUTPUT GRID NETWORK
!           ---------------------------------


      ZEPSIL=1.E-5

      DO JLEN = 1,KLEN
        ZLAO = PLAT(JLEN)

! KLA(JLEN): first row to the south of PLAT(JLEN)

        KLA(JLEN) = ISRCHFGT(KDGL,ZYIN(1),1,ZLAO) - 1
        KLA(JLEN)=MAX(KDGUN,MIN(KDGUX,KLA(JLEN)))
      ENDDO
      DO JLEN = 1,KLEN

        ZLAO = PLAT(JLEN)
        ZLOO = PLON(JLEN)

!*       1.1. LOCATE FIRST ROW NUMBER (KLA(JLEN)) TO THE SOUTH
!*            OF ZLAO, AND THE TWO Y POINT NUMBERS IMMEDIATELY
!*            TO THE WEST (KLON(JLEN) AND KLOS(JLEN)).
!   / Remark: hereafter klon,klonn mean south and klos,kloss mean north,
!             i.e. just the opposite of what one would expect; This is
!             because the indexing convention of rows is
!             just the opposite in ARPEGE  and ALADIN./

        ZDLON = PDELX
        ZDLOS = PDELX
        KLON(JLEN)=ISRCHFGT(KDLSM,ZXIN(1),1,ZLOO) - 1
        KLON(JLEN)=MAX(KDLUN,MIN(KLON(JLEN),KDLUX))
        ILO1=KLON(JLEN)
        ILA1=KLA(JLEN)
        ILO2=MIN(KLON(JLEN)+1,KDLUX)
        ILA2=KLA(JLEN)
        ILO3=KLON(JLEN)
        ILA3=MIN(KLA(JLEN)+1,KDGUX)
        ILO4=MIN(KLON(JLEN)+1,KDLUX)
        ILA4=MIN(KLA(JLEN)+1,KDGUX)
!jfe  KLOS(JLEN)=ILO4
        KLOS(JLEN)=ILO3

        IF(KBINL.EQ.0) THEN

          ZDLONN = PDELX
          ZDLOSS = PDELX
          ILO5=KLON(JLEN)
          ILA5=MAX(KLA(JLEN)-1,KDGUN)
          ILO6=MIN(KLON(JLEN)+1,KDLUX)
          ILA6=MAX(KLA(JLEN)-1,KDGUN)
          ILO7=MAX(KLON(JLEN)-1,KDLUN)
          ILA7=KLA(JLEN)
          ILO8=MIN(KLON(JLEN)+2,KDLUX)
          ILA8=KLA(JLEN)
          ILO9=MAX(KLON(JLEN)-1,KDLUN)
          ILA9=MIN(KLA(JLEN)+1,KDGUX)
          ILO10=MIN(KLON(JLEN)+2,KDLUX)
          ILA10=MIN(KLA(JLEN)+1,KDGUX)
          ILO11=KLON(JLEN)
          ILA11=MIN(KLA(JLEN)+2,KDGUX)
          ILO12=MIN(KLON(JLEN)+1,KDLUX)
          ILA12=MIN(KLA(JLEN)+2,KDGUX)
          KLONN(JLEN)  = ILO5
!jfe     KLOSS(JLEN)  = ILO12
          KLOSS(JLEN)  = ILO11

        ENDIF

!*       1.2. LAND - SEA - ICE MASK.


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
            IF(PTSOUT(JLEN).LE.PTMERGL.AND.KLSIM.EQ.2) IMKOUT=2
          ELSE
            IMKOUT=3
          ENDIF

          IMKIN1=NINT(PLSMIN(ILO1,ILA1))
          IF(IMKIN1.EQ.0)THEN
            IMKIN1=1
            IF(PTSIN(ILO1,ILA1).LE.PTMERGL.AND.KLSIM.EQ.2) IMKIN1=2
          ELSE
            IMKIN1=3
          ENDIF

          IMKIN2=NINT(PLSMIN(ILO2,ILA2))
          IF(IMKIN2.EQ.0)THEN
            IMKIN2=1
            IF(PTSIN(ILO2,ILA2).LE.PTMERGL.AND.KLSIM.EQ.2) IMKIN2=2
          ELSE
            IMKIN2=3
          ENDIF

          IMKIN3=NINT(PLSMIN(ILO3,ILA3))
          IF(IMKIN3.EQ.0)THEN
            IMKIN3=1
            IF(PTSIN(ILO3,ILA3).LE.PTMERGL.AND.KLSIM.EQ.2) IMKIN3=2
          ELSE
            IMKIN3=3
          ENDIF

          IMKIN4=NINT(PLSMIN(ILO4,ILA4))
          IF(IMKIN4.EQ.0)THEN
            IMKIN4=1
            IF(PTSIN(ILO4,ILA4).LE.PTMERGL.AND.KLSIM.EQ.2) IMKIN4=2
          ELSE
            IMKIN4=3
          ENDIF

          IF(KBINL.EQ.0) THEN

            IMKIN5=NINT(PLSMIN(ILO5,ILA5))
            IF(IMKIN5.EQ.0)THEN
              IMKIN5=1
              IF(PTSIN(ILO5,ILA5).LE.PTMERGL.AND.KLSIM.EQ.2) IMKIN5=2
            ELSE
              IMKIN5=3
            ENDIF

            IMKIN6=NINT(PLSMIN(ILO6,ILA6))
            IF(IMKIN6.EQ.0)THEN
              IMKIN6=1
              IF(PTSIN(ILO6,ILA6).LE.PTMERGL.AND.KLSIM.EQ.2) IMKIN6=2
            ELSE
              IMKIN6=3
            ENDIF

            IMKIN7=NINT(PLSMIN(ILO7,ILA7))
            IF(IMKIN7.EQ.0)THEN
              IMKIN7=1
              IF(PTSIN(ILO7,ILA7).LE.PTMERGL.AND.KLSIM.EQ.2) IMKIN7=2
            ELSE
              IMKIN7=3
            ENDIF

            IMKIN8=NINT(PLSMIN(ILO8,ILA8))
            IF(IMKIN8.EQ.0)THEN
              IMKIN8=1
              IF(PTSIN(ILO8,ILA8).LE.PTMERGL.AND.KLSIM.EQ.2) IMKIN8=2
            ELSE
              IMKIN8=3
            ENDIF

            IMKIN9=NINT(PLSMIN(ILO9,ILA9))
            IF(IMKIN9.EQ.0)THEN
              IMKIN9=1
              IF(PTSIN(ILO9,ILA9).LE.PTMERGL.AND.KLSIM.EQ.2) IMKIN9=2
            ELSE
              IMKIN9=3
            ENDIF

            IMKIN10=NINT(PLSMIN(ILO10,ILA10))
            IF(IMKIN10.EQ.0)THEN
              IMKIN10=1
              IF(PTSIN(ILO10,ILA10).LE.PTMERGL.AND.KLSIM.EQ.2) IMKIN10=2
            ELSE
              IMKIN10=3
            ENDIF

            IMKIN11=NINT(PLSMIN(ILO11,ILA11))
            IF(IMKIN11.EQ.0)THEN
              IMKIN11=1
              IF(PTSIN(ILO11,ILA11).LE.PTMERGL.AND.KLSIM.EQ.2) IMKIN11=2
            ELSE
              IMKIN11=3
            ENDIF

            IMKIN12=NINT(PLSMIN(ILO12,ILA12))
            IF(IMKIN12.EQ.0)THEN
              IMKIN12=1
              IF(PTSIN(ILO12,ILA12).LE.PTMERGL.AND.KLSIM.EQ.2) IMKIN12=2
            ELSE
              IMKIN12=3
            ENDIF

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

        IF(KBINL.EQ.1) THEN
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

        IF(KBINL.EQ.1) THEN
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

!*       1.3. COMPUTE RELATIVE DISTANCES.

        ZDXN = ZLOO/ZDLON + 1. - KLON(JLEN)
        ZDXS = ZLOO/ZDLOS + 1. - KLOS(JLEN)

!**** ! ZDY is at first computation absolute, divided later.

        ZDY  = ZLAO - ZYIN(KLA(JLEN))


!*       1.4. COMPUTE THE WEIGHTS OF NEAREST POINTS.

        IF(KBINL.EQ.0) THEN

          ZDXNN = ZLOO/ZDLONN + 1. - KLONN(JLEN)
          ZDXSS = ZLOO/ZDLOSS + 1. - KLOSS(JLEN)
          ZDY10 = PDELY
          ZDY21 = PDELY
          ZDY32 = PDELY

!*       1.4.1 L - polynom in x- direction; nothern parallel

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

!*       1.4.2 L - polynom in x- direction; southern parallel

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

!*       1.4.3 L - polynom in y- direction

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

!*       1.4.4 linear parts for extreme rows

!        ZWXNN=ZWLSI6*(1.+ZWLSI5*(ZDXNN-1.))/(1.+ZWLSI5*(1.-1.))
          ZWXNN=ZWLSI6*(1.+ZWLSI5*(ZDXNN-1.))

!        ZCXNN=ZWLSI5*(1.+ZWLSI6*(ZDXNN-1.-1.))/(1.+ZWLSI6*(-1.-1.))
          ZCXNN=1.-ZWXNN

!        ZWXSS=ZWLSI12*(1.+ZWLSI11*(ZDXSS-1.))/(1.+ZWLSI11*(1.-1.))
          ZWXSS=ZWLSI12*(1.+ZWLSI11*(ZDXSS-1.))

!        ZCXSS=ZWLSI11*(1.+ZWLSI12*(ZDXSS-1.-1.))/(1.+ZWLSI12*(-1.-1.))
          ZCXSS=1.-ZWXSS

!*       1.4.5 Weights for 12 points first, for 4 points otherwise.


!    ******************************************************************

!    ******************************************************************

!                       * Numbering of points *
!                       -----------------------

!                             11      12

!                      9       3       4      10

!                      7       1       2       8

!                              5       6

!    ******************************************************************
          PWXX(JLEN,1)  = ZWXN1*ZWY1
          PWXX(JLEN,2)  = ZWXN2*ZWY1
          PWXX(JLEN,3)  = ZWXS1*ZWY2
          PWXX(JLEN,4)  = ZWXS2*ZWY2
          PWXX(JLEN,5)  = ZCXNN*ZWY0
          PWXX(JLEN,6)  = ZWXNN*ZWY0
          PWXX(JLEN,7)  = ZWXN0*ZWY1
          PWXX(JLEN,8)  = ZWXN3*ZWY1
          PWXX(JLEN,9)  = ZWXS0*ZWY2
          PWXX(JLEN,10) = ZWXS3*ZWY2
          PWXX(JLEN,11) = ZCXSS*ZWY3
          PWXX(JLEN,12) = ZWXSS*ZWY3

        ELSE
          ZDY=ZDY/PDELY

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

          PWXX(JLEN,1)  = ZCXN*ZCY
          PWXX(JLEN,2)  = ZWXN*ZCY
          PWXX(JLEN,3)  = ZCXS*ZWY
          PWXX(JLEN,4)  = ZWXS*ZWY

        ENDIF

      ENDDO

      RETURN
      END SUBROUTINE SUEHOW


