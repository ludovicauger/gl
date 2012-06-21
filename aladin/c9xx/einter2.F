      SUBROUTINE EINTER2(PZ0,KLAT0,KLON0,KNCH,PZI,KLAT,KLON,KNPT,
     &                   PDELX,PDELY,KPP,KNCO,KULOUT)

      USE YEMCLI   , ONLY : NILCLI1  ,NJLCLI1
      USE YOMCLI   , ONLY : LGLOBE   ,NGLOBX   ,NGLOBY
      USE YOMCST   , ONLY : RPI      ,RA

!     PURPOSE.
!     --------

!       Interpolation of a field from a finer grid.

!**   INTERFACE.
!     ----------
!     CALL EINTER2(PZ0,KLAT0,KLON0,KNCH,PZI,KLAT,KLON,KNPT,
!    &             PDELX,PDELY,KPP,KNCO,KULOUT)
!        PZ0   = initial fields
!        KLAT0 = number of latitudes  of the initial grid
!                  2  latitudes are added beyond each pole
!        KLON0 = number of longitudes of the initial grid
!                  4 longitudes are duplicated : 2 on each side
!        KNCH  = number of fields to interpolate
!        PZI   = interpolated fields                           (output)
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
!       Each value is interpolated from the 12 nearest points of the initial
!       grid.
!       Then the values of the box (subgrid) are averaged

!     EXTERNALS.
!     ----------

!       EGGRVS

!     AUTHORS.
!     --------

!         J.F. GELEYN  M. DEQUE  1 FEB 91.

!     MODIFICATION
!     ------------

!     E. CORDO 92-04-01:the final grid and the subgrid are regular grid
!                       (geographical or in plan-progection)
!     Checked 95-06-04 :  F90-LD
!     L. Gerard JUNE 1997: Support not global grids.
!        KPP   = size of the box
!        KNCO  = KPP*KPP
!     P. Le Moigne 98-06-11: coordinate transform in one go (call eggrvs)
!      ---------------------------------------------------------------------- 

      IMPLICIT LOGICAL(L)

      REAL PZI(KNPT,KNCH),PZ0(KLON0,KLAT0,KNCH)
      REAL ZWGT12(KNCO,12),ZGM(KNCO*KLAT*KLON)
      REAL ZGNORX(KNCO*KLAT*KLON),ZGNORY(KNCO*KLAT*KLON)
      REAL ZXCO  (KNCO*KLAT*KLON),ZYCO  (KNCO*KLAT*KLON)
      INTEGER IXX(KNCO),IYY(KNCO)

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
     &  WRITE(KULOUT,'('' EINTER2 : CAUTION !'',/,
     &  '' EITHER YOU ARE USING OLD E923, OR'',
     &  '' THERE IS A BUG IN THE SIZE OF DATASET (ARGUMENT 2 OR 3)'')')

      IF (LGLOBE) THEN
! global dataset
        IPAUT=(KLON0-4)/2
        DO JFL=1,KNCH
          DO JI=3,IPAUT+2
            PZ0(JI,1,JFL)=PZ0(JI+IPAUT,4,JFL)
            PZ0(JI+IPAUT,1,JFL)=PZ0(JI,4,JFL)
            PZ0(JI,2,JFL)=PZ0(JI+IPAUT,3,JFL)
            PZ0(JI+IPAUT,2,JFL)=PZ0(JI,3,JFL)
            PZ0(JI,KLAT0,JFL)=PZ0(JI+IPAUT,KLAT0-3,JFL)
            PZ0(JI+IPAUT,KLAT0,JFL)=PZ0(JI,KLAT0-3,JFL)
            PZ0(JI,KLAT0-1,JFL)=PZ0(JI+IPAUT,KLAT0-2,JFL)
            PZ0(JI+IPAUT,KLAT0-1,JFL)=PZ0(JI,KLAT0-2,JFL)
          ENDDO

          DO JJ=1,KLAT0
            PZ0(1,JJ,JFL)=PZ0(KLON0-3,JJ,JFL)
            PZ0(2,JJ,JFL)=PZ0(KLON0-2,JJ,JFL)
            PZ0(KLON0-1,JJ,JFL)=PZ0(3,JJ,JFL)
            PZ0(KLON0,JJ,JFL)=PZ0(4,JJ,JFL)
          ENDDO
        ENDDO
      ELSE
! non-global input grid: just duplicate border values into margins
        DO JFL=1,KNCH
          DO JI=3,KLON0-3
            PZ0(JI,1,JFL)=PZ0(JI,3,JFL)
            PZ0(JI,2,JFL)=PZ0(JI,3,JFL)
            PZ0(JI,KLAT0-1,JFL)=PZ0(JI,KLAT0-2,JFL)
            PZ0(JI,KLAT0,JFL)=PZ0(JI,KLAT0-2,JFL)
          ENDDO
          DO JJ=1,KLAT0
            PZ0(1,JJ,JFL)=PZ0(3,JJ,JFL)
            PZ0(2,JJ,JFL)=PZ0(3,JJ,JFL)
            PZ0(KLON0-1,JJ,JFL)=PZ0(KLON0-2,JJ,JFL)
            PZ0(KLON0,JJ,JFL)=PZ0(KLON0-2,JJ,JFL)
          ENDDO
        ENDDO
      ENDIF

!     2. Bulk summation.

      ICO=KNCO*KLAT*KLON
      INDICE=0
      ZCONO=1./REAL(KPP)
      DO JJ=1,KLAT
        DO JI=1,KLON

!     Calculation of the coordinates of the points in the box
          DO JL=1,KPP
            DO JK=1,KPP
              IZ=(JL-1)*KPP + JK + ((JI-1+(JJ-1)*KLON))*KPP*KPP
              ZXCO(IZ)=(REAL(JI)-1.5)*PDELX
     &                 +(REAL(JK)-0.5)*PDELX*ZCONO
              ZYCO(IZ)=(REAL(JJ)-1.5)*PDELY
     &                 +(REAL(JL)-0.5)*PDELY*ZCONO
            ENDDO
          ENDDO

        ENDDO
      ENDDO

!     Coordinate transform.
      CALL EGGRVS(RPI,RA,PDELX,PDELY,ICO,1,ICO,KULOUT,
     &            ZXCO,ZYCO,ZGM,ZGNORX,ZGNORY)

      DO JJ=1,KLAT
        DO JI=1,KLON

!     Loop in the box
          DO JM=1,KNCO
! the interpolation values are localised.
            IM=JM+(JI-1+(JJ-1)*KLON)*KNCO
            ZX=MOD( ZGX/RPI/2.*ZXCO(IM) , ZGX )
            IXX(JM)=INT( 3.5 + ZX - II1 )
            ZXX=3.5 + ZX - II1 - IXX(JM)
            ZCX=1.-ZXX
            ZY=ZGY/RPI*(RPI/2.+ZYCO(IM))
            IYY(JM)=INT( 3.5 + ZY - IJ1 )
            ZYY=3.5 + ZY - IJ1 - IYY(JM)
            ZCY=1.-ZYY
! the linear interpolation weights are set (multiplied by 24 to save time).
            ZWGT12(JM,1)=3.*(8.*ZXX*ZYY+ZXX*ZCX*(ZXX-ZCX+2.*ZYY)
     &       +ZYY*ZCY*(ZYY-ZCY+2.*ZXX))
            ZWGT12(JM,2)=3.*(8.*ZCX*ZYY+ZCX*ZXX*(ZCX-ZXX+2.*ZYY)
     &       +ZYY*ZCY*(ZYY-ZCY+2.*ZCX))
            ZWGT12(JM,3)=3.*(8.*ZCX*ZCY+ZCX*ZXX*(ZCX-ZXX+2.*ZCY)
     &       +ZCY*ZYY*(ZCY-ZYY+2.*ZCX))
            ZWGT12(JM,4)=3.*(8.*ZXX*ZCY+ZXX*ZCX*(ZXX-ZCX+2.*ZCY)
     &       +ZCY*ZYY*(ZCY-ZYY+2.*ZXX))
            ZWGT12(JM, 5)=ZXX*ZCX*(ZCX-ZXX-6.*ZYY)
            ZWGT12(JM, 6)=ZYY*ZCY*(ZCY-ZYY-6.*ZXX)
            ZWGT12(JM, 7)=ZYY*ZCY*(ZCY-ZYY-6.*ZCX)
            ZWGT12(JM, 8)=ZCX*ZXX*(ZXX-ZCX-6.*ZYY)
            ZWGT12(JM, 9)=ZCX*ZXX*(ZXX-ZCX-6.*ZCY)
            ZWGT12(JM,10)=ZCY*ZYY*(ZYY-ZCY-6.*ZCX)
            ZWGT12(JM,11)=ZCY*ZYY*(ZYY-ZCY-6.*ZXX)
            ZWGT12(JM,12)=ZXX*ZCX*(ZCX-ZXX-6.*ZCY)
          ENDDO

          INDICE=INDICE+1
          DO JM=1,KNCO
            IXM=IXX(JM)
            IYM=IYY(JM)
            DO JFL=1,KNCH
              PZI(INDICE,JFL)=PZI(INDICE,JFL)+
     &                       (ZWGT12(JM, 1)*PZ0(IXM+1,IYM+1,JFL)
     &                       +ZWGT12(JM, 2)*PZ0(IXM  ,IYM+1,JFL)
     &                       +ZWGT12(JM, 3)*PZ0(IXM  ,IYM  ,JFL)
     &                       +ZWGT12(JM, 4)*PZ0(IXM+1,IYM  ,JFL)
     &                       +ZWGT12(JM, 5)*PZ0(IXM+2,IYM+1,JFL)
     &                       +ZWGT12(JM, 6)*PZ0(IXM+1,IYM+2,JFL)
     &                       +ZWGT12(JM, 7)*PZ0(IXM  ,IYM+2,JFL)
     &                       +ZWGT12(JM, 8)*PZ0(IXM-1,IYM+1,JFL)
     &                       +ZWGT12(JM, 9)*PZ0(IXM-1,IYM  ,JFL)
     &                       +ZWGT12(JM,10)*PZ0(IXM  ,IYM-1,JFL)
     &                       +ZWGT12(JM,11)*PZ0(IXM+1,IYM-1,JFL)
     &                       +ZWGT12(JM,12)*PZ0(IXM+2,IYM  ,JFL))
            ENDDO
          ENDDO

        ENDDO
      ENDDO

!     3. Normalisation.

      ZCONO2=1./REAL(24*KNCO)
      DO JFL=1,KNCH
        DO J=1,KNPT
          PZI(J,JFL)=PZI(J,JFL)*ZCONO2
        ENDDO
      ENDDO

      RETURN
      END SUBROUTINE EINTER2
