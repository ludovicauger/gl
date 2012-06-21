      SUBROUTINE GEO923(KPINT,KLEN,PBO,PLONG,PMU,PSLAC,PSLOC,PCLOC)


      USE YOMDIM   , ONLY : NDGL     ,NDLON
      USE YOMDIL   , ONLY : NPOTYP   ,SLAPO    ,GLAPO    ,SLOPO    ,
     &            GLOPO    ,FACDI
      USE YOMCST   , ONLY : RPI
      USE YOMLEG   , ONLY : RW       ,RMU
      USE YOMGEM   , ONLY : NLOEN    ,NSTTYP   ,RMUCEN   ,RLOCEN   ,
     &            RSTRET

#ifdef DOC
!**** *GEO923*

!     PURPOSE.
!     --------
!      Compute the constants (YOMDIL) and fields related to the geometry
!      which are used by configuration 923.

!     INTERFACE.
!     ----------
!      CALL GEO923(KPINT,PMU,PSLAC,PSLOC,PCLOC)
!          KPINT : size of interpolation box                        ( input)
!          KLEN  : real size of grid                                (output)
!          PBO   : sine of the boundary latitudes of the NDGL boxes |
!          PLONG : cosine of latitude on the computation grid       |
!          PMU   : sine of latitude on the computation grid         | output
!          PSLAC : sine of the latitudes of the subgrid             | fields
!          PSLOC : sine of the longitudes of the subgrid            |
!          PCLOC : cosine of the longitudes of the subgrid          |

!     AUTHORS.
!     --------
!      D. Giard 97-03-13 from INCLIx

!     MODIFICATIONS.
!     --------------
!     ------------------------------------------------------------------

#endif
      IMPLICIT LOGICAL(L)

      REAL PBO(NDGL+1),PLONG(NDGL)
      REAL PMU((NDGL+2)*NDLON),PSLAC(NDGL*KPINT)
      REAL PSLOC(NDLON*KPINT,NDGL),PCLOC(NDLON*KPINT,NDGL)

!  YOMDIL

      SLAPO = RMUCEN
      GLAPO = SQRT(1.-RMUCEN**2)
      SLOPO = SIN(RLOCEN)
      GLOPO = COS(RLOCEN)
      FACDI = RSTRET
      NPOTYP= NSTTYP

!  PBO = Sine of the boundary latitudes of the NDGL boxes.

      PBO(1) = 1.
      DO JJ=1,NDGL-1
        IND = MIN(JJ,NDGL+1-JJ)
        PBO(JJ+1) = PBO(JJ) - 2.*RW(IND)
      ENDDO
      PBO(NDGL+1) = -1.

!  PLONG = Cosine of latitude on the computation grid.

      DO JJ=1,NDGL
        IND = MIN(JJ,NDGL+1-JJ)
        PLONG(JJ) = SQRT(1.-RMU(IND)**2)
      ENDDO

!  PMU   = Sine of latitude on the computation grid.
!  PSLAC = Sine of the latitudes of the subgrid.
!  PSLOC = Sine of the longitudes of the subgrid.
!  PCLOC = Cosine of the longitudes of the subgrid.

      ZC1 = 1./REAL(KPINT)
      ZC2 = 2.*RPI*ZC1
      ZC3 = .5*REAL(1+KPINT)
      ILEN = 0
      DO JJ=1,NDGL
        ZCJ = ZC2/REAL(NLOEN(JJ))
        DO J=1,NLOEN(JJ)
          PMU(J+ILEN) = RMU(JJ)
        ENDDO
        DO J=1,KPINT
          PSLAC((JJ-1)*KPINT+J) = PBO(JJ) + ZC1*(PBO(JJ+1)-
     &     PBO(JJ))*(J-.5)
        ENDDO
        DO J=1,NLOEN(JJ)*KPINT
          PSLOC(J,JJ) = SIN( ZCJ*(J-ZC3) )
          PCLOC(J,JJ) = COS( ZCJ*(J-ZC3) )
        ENDDO
        ILEN = ILEN + NLOEN(JJ)
      ENDDO
      KLEN = ILEN

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE GEO923
