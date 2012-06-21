      SUBROUTINE EINTER7 (PZ0,KLAT0,KLON0,KNCH,PZI,PZS,KLAT,KLON,KNPT
     &,PDELX,PDELY,KPP,KNCO,KULOUT
     &,PSEA0,PSEA1,PSEA2,PSEA3,PSPCM)

!     PURPOSE.
!     --------

!       Interpolation of a field from a finer grid :
!        fields with sea/land contrast

!**   INTERFACE.
!     ----------
!     CALL EINTER7 (PZ0,KLAT0,KLON0,KNCH,PZI,PZS,KLAT,KLON,KNPT
!    $,PDELX,PDELY,KPP,KNCO,KULOUT
!    $,PSEA0,PSEA1,PSEA2,PSEA3,PSPCM)

!        KLAT  = number of latitudes of the final grid
!        KLON  = number of longitudes of the final grid
!        KLAT0 = number of latitudes of the initial grid
!                  2  latitudes are added beyond each pole
!        KLON0 = number of longitudes of the initial grid
!                  4 longitudes are duplicated : 2 on each side
!        KPP   = size of the box
!        KNCH  = number of field to interpolate
!        KNPT  = number of points of the final grid (KLAT*KLON)
!        KNCO  = KPP*KPP
!        PZI   = interpolated field (output)
!        PZS   = secondary interpolated field (output)
!        PSEA0 = fraction of sea on the initial grid
!        PSEA1 = fraction of sea on the final grid (result of the 12 pt. inter.)
!        PSEA2 = fraction of sea on the final grid (reference value)
!        PSEA3 = PSEA1
!        PSPCM = threshold to define continents from the above reference
!        PZ0   = initial field
!        PDEX,PDELY=size of final grid (m or rad.)
!        KULOUT=unit of output file
!        IXX,IYY = working arrays

!     METHOD.
!     -------

!       The field is first calculated on a subgrid of the final grid.
!       Each value is interpolated from the 12 nearest points of the initial grid.
!       Then the values of the box (subgrid) are averaged (only for the points
!       which belong to the same sea/land category as the final point)

!     EXTERNALS.
!     ----------

!       EGGRVS

!     AUTHORS.
!     --------

!         J.F. GELEYN  M. DEQUE  1 FEB 91.

!     MODIFICATION
!     ------------

!         J.-F. GELEYN 3/95:the final grid and the subgrid are regular grid
!                           (geographical or in plan-progection)
!         P. Le Moigne 11/95: initialization of PZS to -99. 
!     P. Le Moigne 98-06-11: coordinate transform in one go (call eggrvs)


      USE YOMCST   , ONLY : RPI      ,RA

      REAL PZI(KNPT,KNCH),PZ0(KLON0,KLAT0,KNCH)
     &,ZWGT12(KNCO,12),PZS(KNPT,KNCH),PSEA3(KNPT)
     &,PSEA0(KLON0,KLAT0),PSEA1(KNPT),PSEA2(KNPT)
     &,ZXCO(KNCO*KLAT*KLON),ZYCO(KNCO*KLAT*KLON),ZZQ(KNPT,KNCH)
     &,ZGM(KNCO*KLAT*KLON),ZGNORX(KNCO*KLAT*KLON),ZGNORY(KNCO*KLAT*KLON)
      INTEGER IXX(KNCO),IYY(KNCO)

!     ------------------------------------------------------------------
!*
!     1. PROCESSING.
!        -----------



!     1.1 Setting initial values to zero and extending the initial grid.


      DO JCH=1,KNCH
        DO J=1,KNPT
          PZI(J,JCH)=0.
          PZS(J,JCH)=0.
          ZZQ(J,JCH)=0.
        ENDDO
      ENDDO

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

!     1.2 Bulk summation.


!     Calculation of the coordinates of the points in the box

      ICO=KNCO*KLAT*KLON
      INDICE=0
      ZCONO=1./REAL(KPP)
      DO JJ=1,KLAT
        DO JI=1,KLON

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

      ZDELX=PDELX
      ZDELY=PDELY
      IULOUT=KULOUT
      CALL EGGRVS(RPI,RA,ZDELX,ZDELY,ICO,1,ICO,IULOUT
     &            ,ZXCO,ZYCO,ZGM,ZGNORX,ZGNORY)

      DO JJ=1,KLAT
        DO JI=1,KLON

          DO JM=1,KNCO

!     Loop in the box : the interpolation values are localised.

            IM=JM+(JI-1+(JJ-1)*KLON)*KNCO
            ZX=REAL(KLON0-4)/RPI/2.*ZXCO(IM)
            ZX=MOD(ZX,REAL(KLON0-4))
            IXX(JM)=INT(2.5+ZX)
            ZXX=2.5+ZX-IXX(JM)
            ZCX=1.-ZXX
            ZY=REAL(KLAT0-4)/RPI*(RPI/2.+ZYCO(IM))
            IYY(JM)=INT(2.5+ZY)
            ZYY=2.5+ZY-IYY(JM)
            ZCY=1.-ZYY

!     Loop in the box : the linear interpolation weights are set
!     (multiplied by 24 to save time).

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
     &         (ZWGT12(JM, 1)*PZ0(IXM+1,IYM+1,JFL)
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
     &         +ZWGT12(JM,12)*PZ0(IXM+2,IYM  ,JFL))
              ZZQ(INDICE,JFL)=ZZQ(INDICE,JFL)+
     &         (ZWGT12(JM, 1)*PZ0(IXM+1,IYM+1,JFL)*PSEA0(IXM+1,IYM+1)
     &         +ZWGT12(JM, 2)*PZ0(IXM  ,IYM+1,JFL)*PSEA0(IXM  ,IYM+1)
     &         +ZWGT12(JM, 3)*PZ0(IXM  ,IYM  ,JFL)*PSEA0(IXM  ,IYM  )
     &         +ZWGT12(JM, 4)*PZ0(IXM+1,IYM  ,JFL)*PSEA0(IXM+1,IYM  )
     &         +ZWGT12(JM, 5)*PZ0(IXM+2,IYM+1,JFL)*PSEA0(IXM+2,IYM+1)
     &         +ZWGT12(JM, 6)*PZ0(IXM+1,IYM+2,JFL)*PSEA0(IXM+1,IYM+2)
     &         +ZWGT12(JM, 7)*PZ0(IXM  ,IYM+2,JFL)*PSEA0(IXM  ,IYM+2)
     &         +ZWGT12(JM, 8)*PZ0(IXM-1,IYM+1,JFL)*PSEA0(IXM-1,IYM+1)
     &         +ZWGT12(JM, 9)*PZ0(IXM-1,IYM  ,JFL)*PSEA0(IXM-1,IYM  )
     &         +ZWGT12(JM,10)*PZ0(IXM  ,IYM-1,JFL)*PSEA0(IXM  ,IYM-1)
     &         +ZWGT12(JM,11)*PZ0(IXM+1,IYM-1,JFL)*PSEA0(IXM+1,IYM-1)
     &         +ZWGT12(JM,12)*PZ0(IXM+2,IYM  ,JFL)*PSEA0(IXM+2,IYM  ))
            ENDDO
          ENDDO

        ENDDO
      ENDDO

!     1.3 Normalisation.


      ZCONO2=1./REAL(24*KNCO)

      DO JFL=1,KNCH
        DO J=1,KNPT
          PZS(J,JFL)=-99.
          IF(PSEA2(J).LE.PSPCM) THEN
            PZI(J,JFL)=(PZI(J,JFL)-ZZQ(J,JFL))*ZCONO2/(1.-PSEA1(J))
            IF (PSEA1(J).GE.0.1) THEN
              PZS(J,JFL)=ZZQ(J,JFL)*ZCONO2/PSEA1(J)
            ENDIF
          ELSE
            IF (PSEA1(J).LE.0.9) THEN
              PZS(J,JFL)=(PZI(J,JFL)-ZZQ(J,JFL))*ZCONO2/(1.-PSEA1(J))
            ENDIF
            PZI(J,JFL)=ZZQ(J,JFL)*ZCONO2/PSEA1(J)
          ENDIF
        ENDDO
      ENDDO

      DO J=1,KNPT
        PSEA3(J)=PSEA1(J)
      ENDDO
      RETURN
      END SUBROUTINE EINTER7
