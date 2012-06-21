      SUBROUTINE EINTER8(PZ0,KLAT0,KLON0,KNCH,PZI,KLAT,KLON,KNPT,
     &                   PDELX,PDELY,KPP,KNCO,KULOUT)

      USE YEMCLI   , ONLY : NILCLI1  ,NJLCLI1
      USE YOMCLI   , ONLY : LGLOBE   ,NGLOBX   ,NGLOBY
      USE YOMCST   , ONLY : RPI      ,RA

!     PURPOSE.
!     --------

!       Interpolation of a field from a finer grid.
!           (using 4 neighbouring points)

!**   INTERFACE.
!     ----------
!     CALL EINTER8(PZ0,KLAT0,KLON0,KNCH,PZI,KLAT,KLON,KNPT,
!    &             PDELX,PDELY,KPP,KNCO,KULOUT)
!        PZ0   = initial fields
!        KLAT0 = number of latitudes  of the initial grid
!                  2  latitudes are added beyond each pole
!        KLON0 = number of longitudes of the initial grid
!                  4 longitudes are duplicated : 2 on each side
!        KNCH  = number of fields to interpolate
!        PZI   = interpolated fields                            (output)
!        KLAT  = number of latitudes  of the final grid
!        KLON  = number of longitudes of the final grid
!        KNPT  = number of points     of the final grid (KLAT*KLON)
!        PDELX,PDELY=size of final grid (m or rad.)
!        KPP   = size of the box
!        KNCO  = KPP*KPP
!        KULOUT= unit of output file

!     METHOD.
!     -------

!       The field is first calculated on a subgrid of the final grid.
!       Each value is interpolated from the 4 nearest points of the initial gri
!       Then the values of the box (subgrid) are averaged

!     EXTERNALS.
!     ----------

!       EGGRVS

!     AUTHORS.
!     --------

!     A. Dziedzic (27 OCT 95.) 
!          from INTER8  (M. DEQUE 18 JULY 95.) 
!          and  EINTER2 (J.F. GELEYN, M. DEQUE 1 FEB 91.)

!     MODIFICATION
!     ------------
!     L. Gerard 10 JUNE 1997: support not global grids.
!     D. Giard  97-11-10    : some more tests
!     P. Le Moigne 98-06-11: coordinate transform in one go (call eggrvs)

      IMPLICIT LOGICAL(L)

      REAL PZI(KNPT,KNCH),PZ0(KLON0,KLAT0,KNCH)
      REAL ZWGT4(KNCO,4),ZXCO(KNCO*KLAT*KLON),ZYCO(KNCO*KLAT*KLON),
     & ZGM(KNCO*KLAT*KLON),ZGNORX(KNCO*KLAT*KLON),ZGNORY(KNCO*KLAT*KLON)
      INTEGER IXX(KNCO),IYY(KNCO)

!c
!c Initial grid: PZ0(KLON0,KLAT0): grille en coord geographiques.
!c Final grid:   PZI(KLON,KLAT) ou PZI(KNPT): coord geog ou projetee !
!c
!c

!     1. Setting initial values to zero and extending the initial grid

      DO JCH=1,KNCH
        DO J=1,KNPT
          PZI(J,JCH)=0.
        ENDDO
      ENDDO

      IF (LGLOBE) THEN
        II1=1
        IJ1=1
        ZGX=REAL(KLON0-4)
        ZGY=REAL(KLAT0-4)
      ELSE
        II1=NILCLI1
        IJ1=NJLCLI1
        ZGX=REAL(NGLOBX)
        ZGY=REAL(NGLOBY)
      ENDIF 

      IF ( LGLOBE .AND. ((KLON0-4-NGLOBX)*(KLAT0-4-NGLOBY).NE.0) )
     &  WRITE(KULOUT,'('' EINTER8 : CAUTION !'',/,
     &  '' EITHER YOU ARE USING OLD E923, OR'',
     &  '' THERE IS A BUG IN THE SIZE OF DATASET (ARGUMENT 2 OR 3)'')')

      IF (LGLOBE) THEN
! GLOBAL input grid: fill the margins to sew the spheric domain
! along X (longitude): take the other border (360 deg longit shift)
! along Y (latitude): take the value coming opposite, at 180 degrees
!                     longitude shift.
! KLON0 includes the margins: KLON0=NGLOBX+4
        IPAUT=(KLON0-4)/2
        DO JFL=1,KNCH
          DO JI=3,IPAUT+2
            PZ0(JI      ,1      ,JFL)=PZ0(JI+IPAUT,4      ,JFL)
            PZ0(JI+IPAUT,1      ,JFL)=PZ0(JI      ,4      ,JFL)
            PZ0(JI      ,2      ,JFL)=PZ0(JI+IPAUT,3      ,JFL)
            PZ0(JI+IPAUT,2      ,JFL)=PZ0(JI      ,3      ,JFL)
            PZ0(JI      ,KLAT0  ,JFL)=PZ0(JI+IPAUT,KLAT0-3,JFL)
            PZ0(JI+IPAUT,KLAT0  ,JFL)=PZ0(JI      ,KLAT0-3,JFL)
            PZ0(JI      ,KLAT0-1,JFL)=PZ0(JI+IPAUT,KLAT0-2,JFL)
            PZ0(JI+IPAUT,KLAT0-1,JFL)=PZ0(JI      ,KLAT0-2,JFL)
          ENDDO
          DO JJ=1,KLAT0
            PZ0(1      ,JJ,JFL)=PZ0(KLON0-3,JJ,JFL)
            PZ0(2      ,JJ,JFL)=PZ0(KLON0-2,JJ,JFL)
            PZ0(KLON0-1,JJ,JFL)=PZ0(3      ,JJ,JFL)
            PZ0(KLON0  ,JJ,JFL)=PZ0(4      ,JJ,JFL)
          ENDDO
        ENDDO
      ELSE
! non-global input grid: just duplicate border values into margins
! Coordinates of grid lower left corner in a global equivalent one:
        DO JFL=1,KNCH
          DO JI=3,KLON0-3
            PZ0(JI,1      ,JFL)=PZ0(JI,3      ,JFL)
            PZ0(JI,2      ,JFL)=PZ0(JI,3      ,JFL)
            PZ0(JI,KLAT0-1,JFL)=PZ0(JI,KLAT0-2,JFL)
            PZ0(JI,KLAT0  ,JFL)=PZ0(JI,KLAT0-2,JFL)
          ENDDO
          DO JJ=1,KLAT0
            PZ0(1      ,JJ,JFL)=PZ0(3      ,JJ,JFL)
            PZ0(2      ,JJ,JFL)=PZ0(3      ,JJ,JFL)
            PZ0(KLON0-1,JJ,JFL)=PZ0(KLON0-2,JJ,JFL)
            PZ0(KLON0  ,JJ,JFL)=PZ0(KLON0-2,JJ,JFL)
          ENDDO
        ENDDO
      ENDIF

!     2. Bulk summation.

      ICO=KNCO*KLAT*KLON
      INDICE=0
      ZCONO=1./REAL(KPP)
!c
!c DEPART DES BOUCLES PRINCIPALES sur la grille de sortie
!c
      DO JJ=1,KLAT
        DO JI=1,KLON

! Calculation of the coordinates of the points in the box
          DO JL=1,KPP
            DO JK=1,KPP
!c le point x=jk ds la boite d'abscisse JI a comme abscisse 
!c jk/kpp * PDELX + l'abscisse de JI
              IZ=(JL-1)*KPP + JK + ((JI-1+(JJ-1)*KLON))*KPP*KPP
              ZXCO(IZ)=(REAL(JI)-1.5)*PDELX
     &                 +(REAL(JK)-0.5)*PDELX*ZCONO
              ZYCO(IZ)=(REAL(JJ)-1.5)*PDELY
     &                 +(REAL(JL)-0.5)*PDELY*ZCONO
            ENDDO
          ENDDO

        ENDDO
      ENDDO

!  Coordinate transform.
      CALL EGGRVS(RPI,RA,PDELX,PDELY,ICO,1,ICO,KULOUT,
     &            ZXCO,ZYCO,ZGM,ZGNORX,ZGNORY)
! ZXCO(1:KNCO) will be the longitudes of the points into the box
! ZYCO(1:KNCO) will be the latitudes  of the points into the box

      DO JJ=1,KLAT
        DO JI=1,KLON

!  Loop in the box : the interpolation values are localised.
          DO JM=1,KNCO

            IM=JM+(JI-1+(JJ-1)*KLON)*KNCO
! NGLOBX grid points cover 2*RPI radians longitude
! zx is the x global grid coordinate in grid mesh units beginning at 0
            ZX=MOD( ZGX/RPI/2.*ZXCO(IM) , ZGX )
! zx=ii1-0.5 is at grid position ixx=3
            ZX=ZX - II1 + 3.5
            IXX(JM)=INT(ZX)
! fractional coordinate inside a mesh:
            ZXX=ZX-IXX(JM)
            ZCX=1.-ZXX

! NGLOBY points cover PI radians latitude
! Origin of global grid is at Latitude -PI/2
            ZY=ZGY/RPI*(RPI/2.+ZYCO(IM))
! zy=ij1-0.5 is at grid position iyy=3
            ZY=ZY - IJ1 + 3.5
            IYY(JM)=INT(ZY)
! fractional coordinate inside a mesh:
            ZYY=ZY-IYY(JM)
            ZCY=1.-ZYY

! the linear interpolation weights are set
            ZWGT4(JM,1)=ZXX*ZYY
            ZWGT4(JM,2)=ZCX*ZYY
            ZWGT4(JM,3)=ZXX*ZCY
            ZWGT4(JM,4)=ZCX*ZCY
          ENDDO

!  Summation

          INDICE=INDICE+1
          DO JM=1,KNCO
            IXM=IXX(JM)
            IYM=IYY(JM)
            DO JFL=1,KNCH
              PZI(INDICE,JFL)=PZI(INDICE,JFL)+
     &                       ( ZWGT4(JM,1)*PZ0(IXM+1,IYM+1,JFL)
     &                       + ZWGT4(JM,2)*PZ0(IXM  ,IYM+1,JFL)
     &                       + ZWGT4(JM,3)*PZ0(IXM+1,IYM  ,JFL)
     &                       + ZWGT4(JM,4)*PZ0(IXM  ,IYM  ,JFL) )
            ENDDO
          ENDDO

        ENDDO
      ENDDO

!     3. Normalisation.

      ZCONO2=1./REAL(KNCO)
      DO JFL=1,KNCH
        DO J=1,KNPT
          PZI(J,JFL)=PZI(J,JFL)*ZCONO2
        ENDDO
      ENDDO

      WRITE(6,'(''----- fin de EINTER8  - OK!'')')

      RETURN
      END SUBROUTINE EINTER8
