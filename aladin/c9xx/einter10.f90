      SUBROUTINE EINTER10(PZ0,KLAT0,KLON0,KNCH,PZI,PZS,KLAT,KLON,KNPT,
     &      PDELX,PDELY,KPP,KNCO,KULOUT,PSEA0,PSEA1,PSEA2,PSEA3,PSPCM)

      USE YEMCLI   , ONLY : NILCLI1  ,NJLCLI1
      USE YOMCLI   , ONLY : LGLOBE   ,NGLOBX   ,NGLOBY
      USE YOMCST   , ONLY : RPI      ,RA

!     PURPOSE.
!     --------

!       Interpolation of a field from a finer grid :
!        fields with sea/land contrast and major/minor averages
!       As EINTER7 but with 4 points interpolation instead of 12

!**   INTERFACE.
!     ----------
!     CALL EINTER10(PZ0,KLAT0,KLON0,KNCH,PZI,PZS,KLAT,KLON,KNPT,
!    &      PDELX,PDELY,KPP,KNCO,KULOUT,PSEA0,PSEA1,PSEA2,PSEA3,PSPCM)

!        PZ0   = initial field
!        KLAT0 = number of latitudes  of the initial grid
!                  2  latitudes are added beyond each pole
!        KLON0 = number of longitudes of the initial grid
!                  4 longitudes are duplicated : 2 on each side
!        KNCH  = number of fields to interpolate
!        PZI   = interpolated fields                           (output)
!        PZS   = secondary interpolated fields                 (output)
!        KLAT  = number of latitudes  of the final grid
!        KLON  = number of longitudes of the final grid
!        KNPT  = number of points     of the final grid (KLAT*KLON)
!        PDEX,PDELY=size of final grid (m or rad.)
!        KPP   = size of the box
!        KNCO  = KPP*KPP
!        KULOUT= unit of output file
!        PSEA0 = fraction of sea on initial grid
!        PSEA1 = fraction of sea on  final  grid (result of 4 pt. inter.)
!        PSEA2 = fraction of sea on  final  grid (reference value)
!        PSEA3 = set equal to PSEA1                            (output)
!        PSPCM = threshold to define continents from the above reference

!     METHOD.
!     -------

!     The field is first calculated on a subgrid of the final grid.
!     Each value is interpolated from the 4 nearest points of the initial grid.
!     Then the values of the box (subgrid) are averaged (only for the points
!     which belong to the same "sea/land" category as the final point)
!       If there is not enough points in the neighbourhood to calculate
!       the secondary average (area < 10%), an alternate (back and forth)
!       research is done to find out a value in this category among the further
!       neighbours in the target grid.

!     EXTERNALS.
!     ----------

!       EGGRVS

!     AUTHORS.
!     --------

!     A. Dziedzic (27 OCT 95.)
!                 from INTRER10 (M. DEQUE 19 JULY 95.) 
!                 and  EINTRER7 (J.F. GELEYN, M. DEQUE 1 FEB 91.)

!     MODIFICATION
!     ------------
!     L. Gerard JUNE 1997: support non global grids.
!     D. Giard   97-11-10: some more tests
!     E. Bazile  98-03-03: Some more tests and corrections in the
!                          alternate research !!!
!     P. Le Moigne 98-06-11: coordinate transform in one go (call eggrvs)
!     --------------------------------------------------------------------

      IMPLICIT LOGICAL(L)

      REAL PZ0(KLON0,KLAT0,KNCH),PZI(KNPT,KNCH),PZS(KNPT,KNCH),
     &     PSEA0(KLON0,KLAT0),PSEA1(KNPT),PSEA2(KNPT),PSEA3(KNPT)
      REAL ZWGT4(KNCO,4),ZXCO(KNCO*KLAT*KLON),ZYCO(KNCO*KLAT*KLON),
     & ZZQ(KNPT,KNCH),ZGM(KNCO*KLAT*KLON),ZGNORX(KNCO*KLAT*KLON),
     & ZGNORY(KNCO*KLAT*KLON)
      INTEGER IXX(KNCO),IYY(KNCO)

!     1. Setting initial values to zero and extending the initial grid.

      DO JCH=1,KNCH
        DO J=1,KNPT
          PZI(J,JCH)=0.
          PZS(J,JCH)=0.
          ZZQ(J,JCH)=0.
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
     &  WRITE(KULOUT,'('' EINTER10 : CAUTION !'',/,
     &  '' EITHER YOU ARE USING OLD E923, OR'',
     &  '' THERE IS A BUG IN THE SIZE OF DATASET (ARGUMENT 2 OR 3)'')')

      IF (LGLOBE) THEN
! global dataset : set extra latitudes and longitudes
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

!  Calculation of the coordinates of the points in the box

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

!  Coordinate transform.

      CALL EGGRVS(RPI,RA,PDELX,PDELY,ICO,1,ICO,KULOUT,
     &            ZXCO,ZYCO,ZGM,ZGNORX,ZGNORY)

      DO JJ=1,KLAT
        DO JI=1,KLON

!  Loop in the box
          DO JM=1,KNCO
! the interpolation values are localised.
            IM=JM+(JI-1+(JJ-1)*KLON)*KNCO
            ZX=MOD( ZGX/RPI/2.*ZXCO(IM) , ZGX )
            ZX=ZX - II1 + 3.5
            IXX(JM)=INT(ZX)
            ZXX=ZX-IXX(JM)
            ZCX=1.-ZXX
            ZY=ZGY/RPI*(RPI/2.+ZYCO(IM))
            ZY=ZY - IJ1 + 3.5
            IYY(JM)=INT(ZY)
            ZYY=ZY-IYY(JM)
            ZCY=1.-ZYY

! the linear interpolation weights are set
            ZWGT4(JM,1)=ZXX*ZYY
            ZWGT4(JM,2)=ZCX*ZYY
            ZWGT4(JM,3)=ZXX*ZCY
            ZWGT4(JM,4)=ZCX*ZCY
          ENDDO

          INDICE=INDICE+1
          DO JM=1,KNCO
            IXM=IXX(JM)
            IYM=IYY(JM)
            DO JFL=1,KNCH
              PZI(INDICE,JFL)=PZI(INDICE,JFL)+
     &         (ZWGT4(JM, 1)*PZ0(IXM+1,IYM+1,JFL)
     &         +ZWGT4(JM, 2)*PZ0(IXM  ,IYM+1,JFL)
     &         +ZWGT4(JM, 3)*PZ0(IXM+1,IYM  ,JFL)
     &         +ZWGT4(JM, 4)*PZ0(IXM  ,IYM  ,JFL))

              ZZQ(INDICE,JFL)=ZZQ(INDICE,JFL)+
     &         (ZWGT4(JM, 1)*PZ0(IXM+1,IYM+1,JFL)*PSEA0(IXM+1,IYM+1)
     &         +ZWGT4(JM, 2)*PZ0(IXM  ,IYM+1,JFL)*PSEA0(IXM  ,IYM+1)
     &         +ZWGT4(JM, 3)*PZ0(IXM+1,IYM  ,JFL)*PSEA0(IXM+1,IYM  )
     &         +ZWGT4(JM, 4)*PZ0(IXM  ,IYM  ,JFL)*PSEA0(IXM  ,IYM  ))
            ENDDO
          ENDDO

        ENDDO
      ENDDO

!     3. Normalisation.

      ZCONO2=1./REAL(KNCO)

!  Securities
      ISMAS=0
      IDIF=0
      DO J=1,KNPT
        IF ( (PSEA2(J).LE.PSPCM.AND.PSEA1(J).GT.0.9) .OR.
     &       (PSEA2(J).GT.PSPCM.AND.PSEA1(J).LT.0.1) ) THEN
          IDIF=IDIF+1
        ENDIF
        IF (PSEA2(J).LE.PSPCM) ISMAS=ISMAS+1
      ENDDO
      WRITE(6,'('' NUMBER OF CONFLICT POINT BETWEEN '',
     &      ''PSEA1 (Int. Mask) AND PSEA2 (Final Mask): I=''
     &        ,I7)')IDIF
      WRITE(6,'('' ISMAS='',I6,'' KNPT='',I6,'' PSPCM='',F5.2)')
     &  ISMAS,KNPT,PSPCM

      IF (ISMAS.EQ.0.OR.ISMAS.EQ.KNPT) THEN
        WRITE(6,'('' SORRY : NEVER SECONDARY TYPE'')')
        DO J=1,KNPT
          WRITE(6,'('' PSEA2('',I6,'')='',F9.4)') J,PSEA2(J)
        ENDDO
        CALL ABOR1
      ENDIF

      DO JFL=1,KNCH

        DO J=1,KNPT
          PZS(J,JFL)=-9999.
          IF (PSEA2(J).LE.PSPCM) THEN
!           Land on the final grid
            IF (PSEA1(J).LE.0.9) THEN
               PZI(J,JFL)=(PZI(J,JFL)-ZZQ(J,JFL))*ZCONO2/(1.-PSEA1(J))
            ELSE
               PZI(J,JFL)=-9999.
            ENDIF
            IF (PSEA1(J).GE.0.1) THEN
               PZS(J,JFL)=ZZQ(J,JFL)*ZCONO2/PSEA1(J)
            ELSE
               PZS(J,JFL)=-9999.
            ENDIF
          ELSE
c           Sea on the final grid
            IF (PSEA1(J).LE.0.9) THEN
              PZS(J,JFL)=(PZI(J,JFL)-ZZQ(J,JFL))*ZCONO2/(1.-PSEA1(J))
            ELSE
              PZS(J,JFL)=-9999.
            ENDIF
            IF (PSEA1(J).GE.0.1) THEN
               PZI(J,JFL)=ZZQ(J,JFL)*ZCONO2/PSEA1(J)
            ELSE
               PZI(J,JFL)=-9999.
            ENDIF
          ENDIF
        ENDDO

        DO J=1,KNPT
          IF ((PZI(J,JFL).LE.-9998).AND.(PSEA2(J).LE.PSPCM)) THEN
!            Land on the final grid
             JY=J+1
             JY=MAX(1,MIN(KNPT,JY))
             IF (PSEA2(JY).LE.PSPCM) THEN
                PZI(J,JFL)=PZI(JY,JFL)
             ELSE
                JY=J-1
                JY=MAX(1,MIN(KNPT,JY))
                IF (PSEA2(JY).LE.PSPCM) THEN
                   PZI(J,JFL)=PZI(JY,JFL)
                ENDIF
             ENDIF
          ENDIF
        ENDDO
        DO J=KNPT,1,-1
          IF ((PZI(J,JFL).LE.-9998).AND.(PSEA2(J).LE.PSPCM)) THEN
!            Land on the final grid
             JY=J-1
             JY=MAX(1,MIN(KNPT,JY))
             IF ((PSEA2(JY).LE.PSPCM).AND.(PZI(JY,JFL).GT.-9998)) THEN
                PZI(J,JFL)=PZI(JY,JFL)
             ELSE
                JY=J+1
                JY=MAX(1,MIN(KNPT,JY))
                IF ((PSEA2(JY).LE.PSPCM).AND.
     &              (PZI(JY,JFL).GT.-9998)) THEN
                   PZI(J,JFL)=PZI(JY,JFL)
                ENDIF
             ENDIF
          ENDIF
        ENDDO
!
        DO J=1,KNPT
          IF (PZS(J,JFL).LE.-9998) THEN
!             Alternate research of a neighbour for the secondary average
            JX=1
            JY=J+1
            JK=MAX(1,MIN(KNPT,JY))
!               beginning of the test
135         IF(((PSEA2(J).LE.PSPCM.AND.PSEA2(JK).GT.PSPCM).OR.
     &         (PSEA2(J).GT.PSPCM.AND.PSEA2(JK).LE.PSPCM)).AND.
     &         (PZI(JK,JFL).GE.-9998.)) GO TO 137
!
            IF (PZS(JK,JFL).GE.-9998) GO TO 136
!               next point to test
            JX=SIGN(IABS(JX)+1,-JX)
            JY=JY+JX
            JK=MAX(1,MIN(KNPT,JY))
            GOTO 135
!                The point is of the same category and PZS <> -9999
136         IF (PZS(J,JFL).LE.-9998.) PZS(J,JFL)=PZS(JK,JFL)
            IF (PZI(J,JFL).LE.-9998.) PZI(J,JFL)=PZI(JK,JFL)
            GO TO 138
!                The point is of the opposite category
137         PZS(J,JFL)=PZI(JK,JFL)
138         CONTINUE
          ENDIF
        ENDDO

      ENDDO

      DO J=1,KNPT
        PSEA3(J)=PSEA1(J)
      ENDDO

      WRITE(6,'(''----- fin de EINTER10 - OK!'')')

      RETURN
      END SUBROUTINE EINTER10
