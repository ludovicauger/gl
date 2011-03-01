SUBROUTINE ELISLAP(P,KLATG,KLONG,KPDG,POCE,PGM,PSPCM,PORTEE)

!**** *ELISLAP*

!     PURPOSE.
!     --------

!       Spatial smoothing of a field by adding the laplacian times a constant
!     factor. This enables to deal with the inhomogeneity of the grid point
!     density. This routine may be called several times to increase smoothing.
!     In the initial version, the logarithm of the field is smoothed.

!**   INTERFACE.
!     ----------

!     *CALL* *ELISLAP*(P,KLATG,KLONG,KPDG,POCE,PSPCM,PORTEE)

!       *P*           - Field to be smoothed (input/output)
!       *KLONG*       - Number of longitudes of the final grid
!       *KLATG*       - Number of latitudes of the final grid
!       *KPDG*        - Number of grid points
!       *POCE*        - Fraction of ocean
!       *PGM*         - Map factor
!       *PSPCM*       - Threshold used to define ocean on the final grid
!       *PORTEE*      - Characteristic length of smoothing

!     METHOD.
!     -------

!       The laplacian is calculated with 5 grid-points .
!     The local scale factor allows to take into account the actual 
!     density. The values are not modified over ocean or sea ice (POCE(.).GT.PSPCM)

!     PORTEE = Characteristic length of the smoothing : if the mesh size is DX,
!     the smoothing consists approximately of weighting the grid-point value
!     by 1-4*(PORTEE/DX)**2 , and the average of the neighbouring points by
!     4*(PORTEE/DX)**2 . The choice of PORTEE must lead to positive values of the
!     former weight , its minimum value being about .25, so that in the high
!     density area the smoothing acts as the previous 9-point smoothing.

!     EXTERNALS.
!     ----------

!           NONE

!     AUTHOR.
!     -------

!         M. DEQUE   1 FEB 91.

!     MODIFICATIONS.
!     --------------
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!        Ryad el Khatib 26 Mars 93 : value of ZPCO increased to 15000.
!        L. Gerard       5/06/1997 : value of ZPC0 decreased to 4000 for LAM
!        D. Giard       15/09/2000 : message passing
!        D. Giard       10/03/2000 : LOG conversion outside of LISLAP (for use 
!              with other fields), characteristic length as argument, cleaning.
!        M. Szczech     15/03/2001 : phasing->al15 (lmessp cleaning)
!    R. El Khatib : 01-12-06 Cleaning sm variables
!    A. Trojakova : 30/05/2006 Bf for map factor addressing on multiproc
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YEMGEO   , ONLY : EDELX    ,EDELY

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPDG 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: P(KPDG) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLATG 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLONG 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POCE(KPDG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGM(KPDG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPCM 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PORTEE 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZWORK(KPDG),ZMASK(KPDG)
INTEGER(KIND=JPIM) :: IADL(KLATG)

INTEGER(KIND=JPIM) :: IADR, IND, JI, JJ, JK

REAL(KIND=JPRB) :: ZDELTA, ZDX2, ZDY2, ZPO2, ZSF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ELISLAP',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------
!*
!     1.  SET INITIAL VALUES
!         ------------------

IADL(1)=0
DO JI = 2,KLATG
  IADL(JI)=IADL(JI-1)+KLONG
ENDDO

ZDX2=EDELX**2
ZDY2=EDELY**2
ZPO2=(2.0_JPRB*PORTEE)**2

DO JK=1,KPDG
  ZWORK(JK)=P(JK)
  ZMASK(JK)=MAX(0.0_JPRB,SIGN(1.0_JPRB,PSPCM-POCE(JK)))
ENDDO

!     ------------------------------------------------------------------
!*
!     2. CALCULATION OF THE LAPLACIAN ; MODIFICATION OF THE INNER POINTS
!        ------------------------------------------------------

DO JJ=2,KLATG-1
  DO JI=2,KLONG-1
    IND=(JJ-1)*KLONG+JI
    IADR=JI+IADL(JJ)
    ZSF=0.25_JPRB*MIN(ZPO2*PGM(IADR)**2,ZDX2,ZDY2)
!     Laplacian
    ZDELTA=ZSF*&
     & ((ZMASK(IND+1    )*(ZWORK(IND+1    )-ZWORK(IND))&
     & +ZMASK(IND-1    )*(ZWORK(IND-1    )-ZWORK(IND)))/ZDX2&
     & +(ZMASK(IND+KLONG)*(ZWORK(IND+KLONG)-ZWORK(IND))&
     & +ZMASK(IND-KLONG)*(ZWORK(IND-KLONG)-ZWORK(IND)))/ZDY2)  
!     Smoothing (only over continent)
    P(IND)=ZWORK(IND)+ZDELTA*ZMASK(IND)
  ENDDO
ENDDO

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ELISLAP',1,ZHOOK_HANDLE)
END SUBROUTINE ELISLAP
