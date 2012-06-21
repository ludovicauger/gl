      SUBROUTINE EINTER1(PZ0,KLAT0,KLON0,KNPT0,KNCH,PZI,KLAT,KLON,KNPT,
     &                   PDELX,PDELY,KPP,KNCO,KULOUT)

      USE YEMCLI   , ONLY : NILCLI1  ,NILCLI2  ,NJLCLI1
      USE YOMCLI   , ONLY : LGLOBE   ,NGLOBX   ,NGLOBY   ,NSLICE
      USE YOMCST   , ONLY : RPI      ,RA

!     PURPOSE.
!     --------

!       Interpolation of a field from a finer grid.

!**   INTERFACE.
!     ----------

!     CALL EINTER1 (PZ0,KLAT0,KLON0,KNPT0,KNCH,PZI,KLAT,KLON,KNPT
!    $            ,PDELX,PDELY,KPP,KNCO,KULOUT)

!        PZ0   = initial fields
!        KLAT0 = number of latitudes  of the initial grid
!        KLON0 = number of longitudes of the initial grid
!        KNPT0 = number of points     of the initial grid (KLAT0*KLON0)
!        KNCH  = number of fields to interpolate
!        PZI   = interpolated fields (output)
!        KLAT  = number of latitudes  of the  final  grid
!        KLON  = number of longitudes of the  final  grid
!        KNPT  = number of points     of the  final  grid (KLAT*KLON)
!        PDELX,PDELY=size of final grid (m or rad.)
!        KPP   = size of the box
!        KNCO  = KPP*KPP
!        KULOUT= unit of output file

!     METHOD.
!     -------

!       The field is first calculated on a subgrid of the final grid.
!       Each value is taken at the nearest point of the initial grid.
!       Then the values of the box (subgrid) are averaged

!     EXTERNAL
!     ---------

!     EGGRVS

!     AUTHORS.
!     --------

!         J.F. GELEYN  M. DEQUE  1 FEB 91.

!     MODIFICATION
!     ------------

!     E. CORDO 92-04-01:the final grid and also the subgrid are regular
!                       (geographical or in plane-projection)
!     Checked 95-06-04  F90-LD
!     L. GERARD 97-06-09: Support not global grids (from E. Cordoneanu 's 
!                         einter1la)
!     D. GIARD  97-11-10: Some more tests
!     P. Le Moigne 98-06-11: coordinate transform in one go (call eggrvs)
!     N. Pristov & M.EL ABED: not global grids (from E. Cordoneanu 's einter1la)
!     P. Le Moigne 98-11-26: spare dynamical memory in case expensive grids.
!      --------------------------------------------------------------------

      IMPLICIT LOGICAL(L)

      REAL PZI(KNPT,KNCH),PZ0(KNPT0,KNCH)
      REAL , ALLOCATABLE :: ZXCO(:), ZYCO(:), ZGM(:)
      REAL , ALLOCATABLE :: ZGNORX(:), ZGNORY(:)
      INTEGER , ALLOCATABLE ::  INBLAT(:), IICO(:)
      INTEGER IXY(KNCO)

!     ------------------------------------------------------------------

      ILONG=INT(KLAT/NSLICE)
      ALLOCATE (INBLAT(0:NSLICE))
      ALLOCATE (IICO(1:NSLICE))
      INBLAT(0)=0

!     1.0 Check kind of grid, set lower left corner global grid coordinate

      IF (LGLOBE) THEN
        II1=1
        IJ1=1
        ZGX=REAL(KLON0)
        ZGY=REAL(KLAT0)
      ELSE
        II1=NILCLI1
        II2=NILCLI2
        IJ1=NJLCLI1
        ZGX=REAL(NGLOBX)
        ZGY=REAL(NGLOBY)
      ENDIF

      IF ( LGLOBE .AND. ((KLON0-NGLOBX)*(KLAT0-NGLOBY).NE.0) )
     &  WRITE(KULOUT,'('' EINTER1 : CAUTION !'',/,
     &  '' EITHER YOU ARE USING OLD E923, OR'',
     &  '' THERE IS A BUG IN THE SIZE OF DATASET (ARGUMENT 2 OR 3)'')')

!     1.1 Set initial values to zero

      DO JCH=1,KNCH
        DO J=1,KNPT
          PZI(J,JCH)=0.
        ENDDO
      ENDDO

!     1.2 Bulk summation.

!     Initialize the number of latitudes and the number of
!     points for each packet.

      ISUMLAT=0
      DO JS=1,NSLICE-1
        INBLAT(JS)=ILONG
        ISUMLAT=ISUMLAT+INBLAT(JS)
        IICO(JS)=KNCO*KLON*INBLAT(JS)
      ENDDO
      INBLAT(NSLICE)=KLAT-ISUMLAT
      IICO(NSLICE)=KNCO*KLON*INBLAT(NSLICE)

!     Calculation of the coordinates of the points in the box

      INDICE=0
      INDEX=1
      ZCONO=1./REAL(KPP)

      DO JS=1,NSLICE
        
        ALLOCATE(ZXCO(IICO(JS)))
        ALLOCATE(ZYCO(IICO(JS)))
        ALLOCATE(ZGM(IICO(JS)))
        ALLOCATE(ZGNORX(IICO(JS)))
        ALLOCATE(ZGNORY(IICO(JS)))

        INDEX=INDEX+INBLAT(JS-1)

        DO JJ=INDEX,INDEX-1+INBLAT(JS)
          DO JI=1,KLON

!      Calculation of the coordinates of the points in the box.

            DO JL=1,KPP
              DO JK=1,KPP
                IZ=(JL-1)*KPP + JK + ((JI-1+(JJ-INDEX)*KLON))*KPP*KPP
                ZXCO(IZ)=(REAL(JI)-1.5)*PDELX
     &                   +(REAL(JK)-0.5)*PDELX*ZCONO
                ZYCO(IZ)=(REAL(JJ)-1.5)*PDELY
     &                   +(REAL(JL)-0.5)*PDELY*ZCONO
              ENDDO
            ENDDO

          ENDDO
        ENDDO
!      Coordinate transform

          CALL EGGRVS(RPI,RA,PDELX,PDELY,IICO(JS),1,IICO(JS),KULOUT,
     &                ZXCO,ZYCO,ZGM,ZGNORX,ZGNORY)

!     Loop in the box : the nearest value is taken.
        IF (LGLOBE) THEN
          DO JJ=INDEX,INDEX-1+INBLAT(JS)
            DO JI=1,KLON

              DO JM=1,KNCO
! ZXCO(1:KNCO), ZYCO(1:KNCO)= geog coord (rad) of the pts in the box
! find the nearest pt in initial grid: (IX,IY)
! first compute zx,zy distances from lower left corner of global grid
! the point (1,1) would have coord ZX=ii1-0.5, zy=ij1-0.5
! NGLOBX grid points cover 2*RPI radians longitude
! ZX=II1-0.5 is at grid position ixx=1
! NGLOBY points cover PI radians latitude
! Origin of global grid is at Latitude -PI/2
                IM=JM+(JI-1+(JJ-INDEX)*KLON)*KNCO
                ZXCO(IM)=MOD(ZXCO(IM),2.*RPI)
                ZX=MOD(ZGX/RPI/2.*ZXCO(IM),ZGX)
                IX=NINT(1.5 + ZX - II1)
                ZY=ZGY/RPI*(RPI/2.+ZYCO(IM))
                IY=NINT(1.5 + ZY - IJ1)
                IXY(JM)=(IY-1)*KLON0+IX
              ENDDO

              INDICE=INDICE+1
              DO JCH=1,KNCH
                DO JM=1,KNCO
                PZI(INDICE,JCH)=PZI(INDICE,JCH)+PZ0(IXY(JM),JCH)
                ENDDO
              ENDDO
  
            ENDDO
          ENDDO
        ELSE
          DO JJ=INDEX,INDEX-1+INBLAT(JS)
            DO JI=1,KLON
  
              DO JM=1,KNCO
                IM=JM+(JI-1+(JJ-INDEX)*KLON)*KNCO
                ZXCO(IM)=MOD(ZXCO(IM),2.*RPI)
                ZX=MOD(ZGX/RPI/2.*ZXCO(IM),ZGX)
                IF(II2.GT.II1) THEN
                  IX=NINT(1.5 + ZX - II1)
                ELSE
                  IX=NINT(1.5 + ZX - II1)+(1+SIGN(1,II2-NINT(0.5 + ZX)))
     &               /2*NGLOBX
                ENDIF
                  ZY=ZGY/RPI*(RPI/2.+ZYCO(IM))
                  IY=NINT(1.5 + ZY - IJ1)
                  IXY(JM)=(IY-1)*KLON0+IX
              ENDDO
  
              INDICE=INDICE+1
              DO JCH=1,KNCH
                DO JM=1,KNCO
                PZI(INDICE,JCH)=PZI(INDICE,JCH)+PZ0(IXY(JM),JCH)
                ENDDO
              ENDDO
  
            ENDDO
          ENDDO
        ENDIF

        DEALLOCATE(ZXCO)
        DEALLOCATE(ZYCO)
        DEALLOCATE(ZGM)
        DEALLOCATE(ZGNORX)
        DEALLOCATE(ZGNORY)

      ENDDO

!     1.3 Normalisation.

      ZCONO1=1./REAL(KNCO)
      DO JCH=1,KNCH
        DO J=1,KNPT
          PZI(J,JCH)=PZI(J,JCH)*ZCONO1
        ENDDO
      ENDDO

      DEALLOCATE(IICO)
      DEALLOCATE(INBLAT)

      RETURN
      END SUBROUTINE EINTER1
