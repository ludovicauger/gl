      SUBROUTINE SUGENORD(KSTTYP,KFPRGP,PSTRET,PMUCEN,PLOCEN,
     &                    PSINLAT,PSINLAM,PCOSLAM,PFPNORX,PFPNORY)
!-----------------------------------------------------------------------
#ifdef DOC
!**** *SUGENORD*  - INITIALIZE DIRECTION OF GEOGRAPHICAL NORTH

!     PURPOSE.
!     --------
!        COMPUTES THE ROTATION MATRIX TO FIND THE GEOGRAPHICAL NORTH, 
!        FROM GRID POINTS ON A TRANSFORMED SHERE.

!**   INTERFACE. *CALL* *SUGENORD*
!     ----------
!        EXPLICIT ARGUMENTS :
!        ------------------
!         KSTTYP           : type of transformation (1 : no rotation ; 2 : rotation) 
!         KFPRGP           : number of points 
!         PSTRET           : stretching factor
!         PMUCEN           : sine of geographical latitude of pole of interest
!         PLOCEN           : geographical longitude of pole of interest
!         PSINLAT          : sine of pseudo-latitude of points
!         PSINLAM, PCOSLAM : sine and cosine of pseudo-longitudes of points
!         PFPNORX          : rotation matrix (sin(alfa))        
!         PFPNORY          : rotation matrix (cos(alfa))       

!        IMPLICIT ARGUMENTS   : none
!        ------------------

!     EXTERNALS.  None
!     ----------
!     AUTHOR.    VINCENT CASSE, RYAD EL KHATIB *METEO-FRANCE*
!     -------
!     MODIFICATIONS.
!     --------------
!        970304 ORIGINAL from previous SUFPG
#endif
!-----------------------------------------------------------------------
      IMPLICIT LOGICAL(L)

      INTEGER, INTENT(IN) :: KSTTYP, KFPRGP
      REAL, INTENT(IN)    :: PSTRET, PMUCEN, PLOCEN
      REAL, INTENT(IN)    :: PSINLAT(KFPRGP)
      REAL, INTENT(IN)    :: PSINLAM(KFPRGP), PCOSLAM(KFPRGP)
      REAL, INTENT(OUT)   :: PFPNORX(KFPRGP), PFPNORY(KFPRGP)

!-----------------------------------------------------------------------

!*       1. COMPUTE ROTATION
!           ----------------

      IF (KSTTYP.EQ.1) THEN
        DO J = 1, KFPRGP
          PFPNORX(J) = 0.
          PFPNORY(J) = 1.
        ENDDO
      ELSEIF(KSTTYP.EQ.2) THEN
        ZLC    = PSTRET
        ZL2C   = 2. * PSTRET
        ZLC2P1 = PSTRET * PSTRET + 1.
        ZLC2M1 = PSTRET * PSTRET - 1.
        ZLSLAP = PMUCEN
        ZLCLAP = SQRT(1. - ZLSLAP*ZLSLAP)
        DO J = 1, KFPRGP
          ZLSLAC = PSINLAT(J)
          ZLA    = ZLC2P1 + ZLC2M1 * ZLSLAC
          ZLB    = ZLC2M1 + ZLC2P1 * ZLSLAC
          ZLCLAC = SQRT(1. - ZLSLAC* ZLSLAC)
          ZLSLOC = PSINLAM(J)
          ZLCLOC = PCOSLAM(J)
          ZLXX   = ZL2C*ZLCLAP*ZLCLAC*ZLCLOC + ZLB*ZLSLAP
          IF (ABS(ZLXX) .GE. ABS(ZLA)) THEN
            ZLAP = ZLC2P1 + ZLC2M1 * ZLSLAP
            ZLD  = - ZL2C * ZLCLAP / (ZLAP * ZLCLAC)
            ZLSLOP = SIN(PLOCEN)
            ZLCLOP = COS(PLOCEN)
            PFPNORX(J) = - ZLD * (ZLSLOC*ZLCLOP-ZLCLOC*ZLSLOP)
            PFPNORY(J) = ZLD * (ZLCLOC*ZLCLOP+ZLSLOC*ZLSLOP)
          ELSE
            ZLD = 1. / SQRT(ZLA*ZLA-ZLXX*ZLXX)
            PFPNORX(J) = - ZLCLAP * ZLSLOC * ZLA * ZLD
            PFPNORY(J) = (ZL2C*ZLSLAP*ZLCLAC-ZLB*ZLCLAP*ZLCLOC)*ZLD
          ENDIF
        ENDDO
      ELSEIF(KSTTYP.EQ.3) THEN
!       Computation with respect to a given reference (real or pseudo-geography) 
        ZLSLAP = PMUCEN
        ZLCLAP = SQRT(1. - ZLSLAP*ZLSLAP)
        ZLSLOP = SIN(PLOCEN)
        ZLCLOP = COS(PLOCEN)
        DO J = 1, KFPRGP
          ZLSLOC = PSINLAM(J)
          ZLCLOC = PCOSLAM(J)
          ZLSLAC = PSINLAT(J)
          ZLCLAC = SQRT(1. - ZLSLAC* ZLSLAC)
          ZLSDELA = ZLSLOC*ZLCLOP-ZLCLOC*ZLSLOP
          ZLCDELA = ZLCLOC*ZLCLOP+ZLSLOC*ZLSLOP
          ZX = ZLSLAC*ZLCLAP - ZLCLAC*ZLSLAP*ZLCDELA
          ZY = ZLCLAC*ZLSDELA
          ZD=1. / SQRT(ZX*ZX + ZY*ZY)
          PFPNORX(J) = ZLCLAP*ZLSDELA*ZD
          PFPNORY(J) = (ZLSLAP*ZLCLAC - ZLSLAC*ZLCLAP*ZLCDELA)*ZD
        ENDDO
      ENDIF

!-----------------------------------------------------------------------
      RETURN
      END SUBROUTINE SUGENORD


