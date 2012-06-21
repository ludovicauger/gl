      SUBROUTINE EINTER6(PZ0,KLAT0,KLON0,KNCH,PZI,KLAT,KLON,KNPT,
     &                   PDELX,PDELY,KPP,KNCO,KULOUT,PSEA0,PSEA,PSPCM)

      USE YOMCST   , ONLY : RPI      ,RA
      USE YEMCLI   , ONLY : NILCLI1  ,NJLCLI1
      USE YOMCLI   , ONLY : LGLOBE   ,NGLOBX   ,NGLOBY

!     PURPOSE.
!     --------

!       Interpolation of a field from a finer grid, with sea/land contrast

!**   INTERFACE.
!     ----------
!     CALL EINTER6(PZ0,KLAT0,KLON0,,KNCH,PZI,KLAT,KLON,KNPT,
!    &             PDELX,PDELY,KPP,KNCO,KULOUT,PSEA0,PSEA,PSPCM)

!        PZ0   = initial field
!        KLAT0 = number of latitudes  of the initial grid
!                  2  latitudes are added beyond each pole
!        KLON0 = number of longitudes of the initial grid
!                  4 longitudes are duplicated : 2 on each side
!        KNCH  = number of fields to interpolate
!        PZI   = interpolated field                             (output)
!        KLAT  = number of latitudes  of the final grid
!        KLON  = number of longitudes of the final grid
!        KNPT  = number of points     of the final grid (KLAT*KLON)
!        PDEX,PDELY = size of final grid (m or rad.)
!        KPP   = size of the box
!        KNCO  = number of points in the box (KPP*KPP)
!        KULOUT= unit of output file
!        PSEA0 = fraction of sea on the initial grid
!        PSEA  = fraction of sea on the  final  grid (reference value)
!        PSPCM = threshold to define continents from the above reference

!     METHOD.
!     -------

!       The field is first calculated on a subgrid of the final grid.
!       Each value is interpolated from the 12 or 4 nearest points of the 
!       initial grid.
!       Then the values of the box (subgrid) are averaged (only for the points
!       which belong to the same sea/land category as the final point)

!     EXTERNALS.
!     ----------

!       EGGRVS

!     AUTHORS.
!     --------

!         J.F. GELEYN  M. DEQUE  1 FEB 91.

!     MODIFICATIONS.
!     --------------

!     E. CORDO     92-04-01 : the final grid and the subgrid are regular grid
!                             (geographical or in plan-progection)
!     Checked      95-06-04 : F90-LD
!     P. Le Moigne 95-11-24 : 4 pts interpolation weights modified (3 and 4)
!     D. Giard     97-10-12 : PSEA1 (interpolated fraction of sea) suppressed.
!                             -> ZWGT recomputed as in INTER6
!     D. Giard     97-11-07 : PSEA1 suppressed
!     L. Gerard   JUNE 1997 : Support not global grids.
!     P. Le Moigne 98-06-11 : coordinate transform in one go (call eggrvs)

!         ---------------------------------------------------------------------

      IMPLICIT LOGICAL(L)

      REAL PZ0(KLON0,KLAT0,KNCH),PZI(KNPT,KNCH),
     &     PSEA0(KLON0,KLAT0),PSEA(KNPT)
      REAL ZWGT12(KNCO,12),ZXCO(KNCO*KLAT*KLON),ZYCO(KNCO*KLAT*KLON),
     &     ZXX(KNCO),ZYY(KNCO),ZGM(KNCO*KLAT*KLON),
     &     ZGNORX(KNCO*KLAT*KLON),ZGNORY(KNCO*KLAT*KLON)
      INTEGER IXX(KNCO),IYY(KNCO)

!     ------------------------------------------------------------------

!     1. PRE-PROCESSING.
!        ---------------

!     1.1 Setting initial values.

      ZEPS12=.25
      ZEPS4=1.E-8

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
     &  WRITE(KULOUT,'('' EINTER6 : CAUTION !'',/,
     &  '' EITHER YOU ARE USING OLD E923, OR'',
     &  '' THERE IS A BUG IN THE SIZE OF DATASET (ARGUMENT 2 OR 3)'')')

!     1.2 Extending the initial grid according to LGLOBE.

      IF (LGLOBE) THEN
! global dataset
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

        DO JI=3,IPAUT+2
          PSEA0(JI      ,1      )=PSEA0(JI+IPAUT,4      )
          PSEA0(JI+IPAUT,1      )=PSEA0(JI      ,4      )
          PSEA0(JI      ,2      )=PSEA0(JI+IPAUT,3      )
          PSEA0(JI+IPAUT,2      )=PSEA0(JI      ,3      )
          PSEA0(JI      ,KLAT0  )=PSEA0(JI+IPAUT,KLAT0-3)
          PSEA0(JI+IPAUT,KLAT0  )=PSEA0(JI      ,KLAT0-3)
          PSEA0(JI      ,KLAT0-1)=PSEA0(JI+IPAUT,KLAT0-2)
          PSEA0(JI+IPAUT,KLAT0-1)=PSEA0(JI      ,KLAT0-2)
        ENDDO
        DO JJ=1,KLAT0
          PSEA0(1      ,JJ)=PSEA0(KLON0-3,JJ)
          PSEA0(2      ,JJ)=PSEA0(KLON0-2,JJ)
          PSEA0(KLON0-1,JJ)=PSEA0(3      ,JJ)
          PSEA0(KLON0  ,JJ)=PSEA0(4      ,JJ)
        ENDDO

      ELSE
! local dataset covering the whole ALADIN domain
! -> just duplicate border values into margins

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

        DO JI=3,KLON0-3
          PSEA0(JI,1      )=PSEA0(JI,3      )
          PSEA0(JI,2      )=PSEA0(JI,3      )
          PSEA0(JI,KLAT0-1)=PSEA0(JI,KLAT0-2)
          PSEA0(JI,KLAT0  )=PSEA0(JI,KLAT0-2)
        ENDDO
        DO JJ=1,KLAT0
          PSEA0(1      ,JJ)=PSEA0(3      ,JJ)
          PSEA0(2      ,JJ)=PSEA0(3      ,JJ)
          PSEA0(KLON0-1,JJ)=PSEA0(KLON0-2,JJ)
          PSEA0(KLON0  ,JJ)=PSEA0(KLON0-2,JJ)
        ENDDO

      ENDIF

!     ------------------------------------------------------------------

!     2. LOOP ON FINAL GRID.
!        -------------------

      ZCONO=1./REAL(KPP)

      ICO=KNCO*KLAT*KLON
      INDICE=0
      DO JJ=1,KLAT
        DO JI=1,KLON

!     2.1 Calculation of the coordinates of the points in the box.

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

!     2.2 Coordinate transform.

      CALL EGGRVS(RPI,RA,PDELX,PDELY,ICO,1,ICO,KULOUT,
     &            ZXCO,ZYCO,ZGM,ZGNORX,ZGNORY)

!     2.3 Loop in the box : the interpolation values are localised.

      DO JJ=1,KLAT
        DO JI=1,KLON

          DO JM=1,KNCO
            IM=JM+(JI-1+(JJ-1)*KLON)*KNCO
            ZX=MOD( ZGX/RPI/2.*ZXCO(IM) , ZGX )
            ZX=3.5+ZX-II1
            IXX(JM)=INT(ZX)
            ZXX(JM)=ZX-IXX(JM)
            ZY=ZGY/RPI*(RPI/2.+ZYCO(IM))
            ZY=3.5+ZY-IJ1
            IYY(JM)=INT(ZY)
            ZYY(JM)=ZY-IYY(JM)
          ENDDO

!     2.4 Checking sea or land.

          INDICE=INDICE+1

          IF (PSEA(INDICE).LE.PSPCM) THEN
! land
            ZWCO1=1.
            ZWCO2=-1.
          ELSE
! sea
            ZWCO1=0.
            ZWCO2=1.
          ENDIF

!     2.5 Loop in the box : the linear 12 pts interpolation weights are set.
!         (multiplied by 24 to save time)

          DO JM=1,KNCO
            ZXM=ZXX(JM)
            ZYM=ZYY(JM)
            IXM=IXX(JM)
            IYM=IYY(JM)
            ZCX=1.-ZXM
            ZCY=1.-ZYM
            ZWGT12(JM, 1)=3.*(8.*ZXM*ZYM+ZXM*ZCX*(ZXM-ZCX+2.*ZYM)
     &       +ZYM*ZCY*(ZYM-ZCY+2.*ZXM))*(ZWCO1+ZWCO2*PSEA0(IXM+1,IYM+1))
            ZWGT12(JM, 2)=3.*(8.*ZCX*ZYM+ZCX*ZXM*(ZCX-ZXM+2.*ZYM)
     &       +ZYM*ZCY*(ZYM-ZCY+2.*ZCX))*(ZWCO1+ZWCO2*PSEA0(IXM  ,IYM+1))
            ZWGT12(JM, 3)=3.*(8.*ZCX*ZCY+ZCX*ZXM*(ZCX-ZXM+2.*ZCY)
     &       +ZCY*ZYM*(ZCY-ZYM+2.*ZCX))*(ZWCO1+ZWCO2*PSEA0(IXM  ,IYM  ))
            ZWGT12(JM, 4)=3.*(8.*ZXM*ZCY+ZXM*ZCX*(ZXM-ZCX+2.*ZCY)
     &       +ZCY*ZYM*(ZCY-ZYM+2.*ZXM))*(ZWCO1+ZWCO2*PSEA0(IXM+1,IYM  ))
            ZWGT12(JM, 5)=ZXM*ZCX*(ZCX-ZXM-6.*ZYM)
     &       *(ZWCO1+ZWCO2*PSEA0(IXM+2,IYM+1))
            ZWGT12(JM, 6)=ZYM*ZCY*(ZCY-ZYM-6.*ZXM)
     &       *(ZWCO1+ZWCO2*PSEA0(IXM+1,IYM+2))
            ZWGT12(JM, 7)=ZYM*ZCY*(ZCY-ZYM-6.*ZCX)
     &       *(ZWCO1+ZWCO2*PSEA0(IXM  ,IYM+2))
            ZWGT12(JM, 8)=ZCX*ZXM*(ZXM-ZCX-6.*ZYM)
     &       *(ZWCO1+ZWCO2*PSEA0(IXM-1,IYM+1))
            ZWGT12(JM, 9)=ZCX*ZXM*(ZXM-ZCX-6.*ZCY)
     &       *(ZWCO1+ZWCO2*PSEA0(IXM-1,IYM  ))
            ZWGT12(JM,10)=ZCY*ZYM*(ZYM-ZCY-6.*ZCX)
     &       *(ZWCO1+ZWCO2*PSEA0(IXM  ,IYM-1))
            ZWGT12(JM,11)=ZCY*ZYM*(ZYM-ZCY-6.*ZXM)
     &       *(ZWCO1+ZWCO2*PSEA0(IXM+1,IYM-1))
            ZWGT12(JM,12)=ZXM*ZCX*(ZCX-ZXM-6.*ZCY)
     &       *(ZWCO1+ZWCO2*PSEA0(IXM+2,IYM  ))
          ENDDO

          ZWGT=0.
          DO JK=1,12
            DO JM=1,KNCO
              ZWGT=ZWGT+ZWGT12(JM,JK)
            ENDDO
          ENDDO
          ZWGT=ZWGT/REAL(24*KNCO)
          IF (ZWGT.GE.ZEPS12) THEN
            ZCONO2=1./REAL(24*KNCO)/ZWGT
          ELSE

!     2.6 Loop in the box : the linear 4 pts interpolation weights are set.

            ZWGT=0.
            DO JM=1,KNCO
              ZXM=ZXX(JM)
              ZYM=ZYY(JM)
              IXM=IXX(JM)
              IYM=IYY(JM)
              ZCX=1.-ZXM
              ZCY=1.-ZYM
              ZWGT12(JM, 1)=ZXM*ZYM*(ZWCO1+ZWCO2*PSEA0(IXM+1,IYM+1))
              ZWGT12(JM, 2)=ZCX*ZYM*(ZWCO1+ZWCO2*PSEA0(IXM  ,IYM+1))
              ZWGT12(JM, 3)=ZCX*ZCY*(ZWCO1+ZWCO2*PSEA0(IXM  ,IYM  ))
              ZWGT12(JM, 4)=ZXM*ZCY*(ZWCO1+ZWCO2*PSEA0(IXM+1,IYM  ))
              ZWGT12(JM, 5)=0.
              ZWGT12(JM, 6)=0.
              ZWGT12(JM, 7)=0.
              ZWGT12(JM, 8)=0.
              ZWGT12(JM, 9)=0.
              ZWGT12(JM,10)=0.
              ZWGT12(JM,11)=0.
              ZWGT12(JM,12)=0.
              ZWGT=ZWGT+ZWGT12(JM,1)+ZWGT12(JM,2)+ZWGT12(JM,3)+
     &         ZWGT12(JM,4)
            ENDDO
            ZWGT=ZWGT/REAL(KNCO)

            IF (ZWGT.LT.ZEPS4) THEN
! the 4 pts interpolation weights are recalculated by inverting the mask.
              DO JM=1,KNCO
                ZXM=ZXX(JM)
                ZYM=ZYY(JM)
                ZCX=1.-ZXM
                ZCY=1.-ZYM
                ZWGT12(JM,1)=ZXM*ZYM-ZWGT12(JM,1)
                ZWGT12(JM,2)=ZCX*ZYM-ZWGT12(JM,2)
                ZWGT12(JM,3)=ZCX*ZCY-ZWGT12(JM,3)
                ZWGT12(JM,4)=ZXM*ZCY-ZWGT12(JM,4)
              ENDDO
              ZWGT=1.-ZWGT
            ENDIF
            ZCONO2=1./REAL(KNCO)/ZWGT

          ENDIF

!     2.7 Interpolation.

          DO JM=1,KNCO
            DO JFL=1,KNCH
              IXM=IXX(JM)
              IYM=IYY(JM)
              PZI(INDICE,JFL)=PZI(INDICE,JFL)
     &         +ZWGT12(JM, 1)*PZ0(IXM+1,IYM+1,JFL)
     &         +ZWGT12(JM, 2)*PZ0(IXM  ,IYM+1,JFL)
     &         +ZWGT12(JM, 3)*PZ0(IXM  ,IYM  ,JFL)
     &         +ZWGT12(JM, 4)*PZ0(IXM+1,IYM  ,JFL)
     &         +ZWGT12(JM, 5)*PZ0(IXM+2,IYM+1,JFL)
     &         +ZWGT12(JM, 6)*PZ0(IXM+1,IYM+2,JFL)
     &         +ZWGT12(JM, 7)*PZ0(IXM  ,IYM+2,JFL)
     &         +ZWGT12(JM, 8)*PZ0(IXM-1,IYM+1,JFL)
     &         +ZWGT12(JM, 9)*PZ0(IXM-1,IYM  ,JFL)
     &         +ZWGT12(JM,10)*PZ0(IXM  ,IYM-1,JFL)
     &         +ZWGT12(JM,11)*PZ0(IXM+1,IYM-1,JFL)
     &         +ZWGT12(JM,12)*PZ0(IXM+2,IYM  ,JFL)
            ENDDO
          ENDDO
          DO JFL=1,KNCH
            PZI(INDICE,JFL)=PZI(INDICE,JFL)*ZCONO2
          ENDDO

        ENDDO
      ENDDO

      RETURN
      END SUBROUTINE EINTER6
