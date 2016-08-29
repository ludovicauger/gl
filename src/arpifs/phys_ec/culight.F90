SUBROUTINE CULIGHT &
 & ( KMODE, KSMAX, KIDIA ,   KFDIA ,  KLON ,   KLEV, PGAW, PGELAT, &
 &   PAP,      PAPH  ,  PAPHI,   PAPHIF,  LDLAND,&
 &   PT    ,   PLU   ,  PMFU,&
 &   PFPLCL,   PFPLCN,&
 &   LDCUM ,   KCBOT ,  KCTOP,&
 &   PLIGH_TOT,  PLIGH_CTG,  PCTOPH, &
 &   PPRECMX,  PICE,   PCDEPTH,  PWMFU, PNOEMI, PNOEMI2D) 

!          THIS ROUTINE CALCULATES LIGHTNING FLASH RATES.

!          P. LOPEZ     ECMWF   (03/2005)
!          J Flemming   ECMWF   (04/2010) ! Prince & Rind 1993 and Meijer 2001 added
!          J Flemming   ECMWF   (04/2010) ! NO emissions  
!
!
!          PURPOSE.
!          --------
!          TO CALCULATE LIGHTNING FLASH RATES (FLASHES/KM2/DAY)
!          FROM INFORMATION COMING FROM THE CONVECTION SCHEME.
!          TOTAL AND CLOUD-TO-GROUND FLASH RATES ARE COMPUTED.
!          Partly inspired from Kurz and Grewe (2002).
! 


!          INTERFACE
!          ---------
!          THIS ROUTINE IS CALLED FROM *CALLPAR*.

!          METHOD.
!          --------
!          

!     PARAMETER     DESCRIPTION                                   UNITS
!     ---------     -----------                                   -----
!     INPUT PARAMETERS (INTEGER):
!
!    *KMODE*        PARAMETERISATION TYPE (1 : 5)
!    *KSMAX*        SPECTRAL RESOLUTION
!    *KIDIA*        START POINT
!    *KFDIA*        END POINT
!    *KLON*         NUMBER OF GRID POINTS PER PACKET
!    *KLEV*         NUMBER OF LEVELS

!    INPUT PARAMETERS (REAL):

! not used at the moment because we want to use linear intepolation
! for fields on the half levels.

!    *PGAW*         GAUSSIAN WEIGHTS Reduced ~ grid box area
!    *PAP*          PRESSURE ON FULL LEVELS                PA
!    *PAPH*         PRESSURE ON HALF LEVELS                PA
!    *PAPHI*        GEOPOTENTIAL ON HALF LEVELS            M2/S2
!    *PAPHIF*       GEOPOTENTIAL ON FULL LEVELS            M2/S2
!    *PT*           TEMPERATURE                            K
!    *PLU*          CONVECTIVE CLOUD CONDENSATE            KG/KG
!    *PMFU*         CONVECTIVE UPDRAUGHT MASS FLUX         KG/(SM2)
!    *PFPLCL*       CONVECTIVE RAIN FLUX                   KG/(SM2)
!    *PFPLCN*       CONVECTIVE SNOW FLUX                   KG/(SM2)
!    *PGELAT*       Latitude (radians) 

!    INPUT PARAMETERS (LOGICAL):
!    *LDCUM*        FLAG: .TRUE. FOR CONVECTIVE POINTS 
!    *LDLAND*       LAND-SEA MASK 

!    INPUT PARAMETERS (INTEGER):

!    *KCBOT*       CONVECTIVE CLOUD BASE LEVEL     
!    *KCTOP*       CONVECTIVE CLOUD TOP LEVEL

!    OUTPUT PARAMETERS (REAL):

!    *PLIGH_TOT*    TOTAL LIGHTNING FLASH RATES               FL/KM2/DAY
!    *PLIGH_CTG*    CLOUD-TO-GROUND LIGHTNING FLASH RATES     FL/KM2/DAY
!    *PCTOPH*       CONVECTIVE CLOUD TOP HEIGHT               KM
!    *PPRECMX*      MAXIMUM CONVECTIVE PRECIPITATION IN THE   KG/(SM2)
!                   VERTICAL.
!    *PICE*         TOTAL CONVECTIVE CLOUD ICE CONTENT        KG/M2 
!    *PCDEPTH*      DEPTH OF CLOUD ABOVE FREEZING LEVEL       KM 
!    *PWMFU*        MEAN UPDRAUGHT MASS FLUX                  M/S
!    *PNOEMI*       3D NO Emissions in                        kg/m*2/s
!    *PNOEMI2D*     2D total NO Emissions in                  kg/m*2/s

!          EXTERNALS
!          ---------

!          MODIFICATIONS
!          -------------
!          support different parameterisations  
!          P Bechtold 18/05/2012   Use RDAYI for 86400
!          J  Flemming 3/07/2013   Remove difference in CTG and IC lighting , introdruce new profile according to Ott et al., 2010
!          N. Semane+P.Bechtold 04/10/2012   add RPLRG for small planet 
!----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCST   , ONLY : RG       ,RLVTT    ,RLSTT    ,RTT      ,&
          &           RD       ,RPI      ,RA,      RNAVO     ,&
          &           RDAYI
USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,&
          & R4IES    ,R5LES    ,R5IES    ,R5ALVCP  ,R5ALSCP  ,&
          & RALVDCP  ,RALSDCP  ,RTWAT    ,RTICE    ,RTICECU  ,&
          & RTWAT_RTICE_R      ,RTWAT_RTICECU_R  
USE YOMDYNCORE, ONLY : RPLRG
USE YOMCHEM   , ONLY : YRCHEM 


IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KMODE 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSMAX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGAW(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGELAT(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PT(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAP(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPH(KLON,0:KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPHIF(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPHI(KLON,0:KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLU(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMFU(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFPLCL(KLON,0:KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFPLCN(KLON,0:KLEV)  
LOGICAL           ,INTENT(IN)    :: LDCUM(KLON)  
LOGICAL           ,INTENT(IN)    :: LDLAND(KLON) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KCBOT(KLON)  
INTEGER(KIND=JPIM),INTENT(IN)    :: KCTOP(KLON) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLIGH_TOT(KLON)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLIGH_CTG(KLON)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCTOPH(KLON)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PPRECMX(KLON)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PICE(KLON)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCDEPTH(KLON)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PWMFU(KLON)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PNOEMI(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PNOEMI2D(KLON)
 
!             LOCAL STORAGE
!             ----- -------

INTEGER(KIND=JPIM) :: JK, JL, IFREEZ, IFREEZ24, IFREEZ15, IX(1), IL1, IL2, IHKM, ISURF 

REAL(KIND=JPRB) :: ZGEO2KM, ZBASHG
REAL(KIND=JPRB) :: ZPCTG, Z1G, ZDEPTH, ZRHO, ZAREA_REF, ZNO, ZNO_CG, ZNO_IC, ZDELPC, ZEN_IC, ZEN_CG, ZTEST, ZDELH, ZASL, ZSCALE 
REAL(KIND=JPRB) :: ZAREA(KLON)
REAL(KIND=JPRB) :: ZHOOK_HANDLE 
LOGICAL         :: LLTEST, LLCSHAPE
REAL(KIND=JPRB) :: ZLI_SCAL, ZLAT  

! Percent of NO emissions in levels 0-17 km for SupTrop(1), Mid-Lat(2), tropics continental(3), tropics marine(4) 
! Ott et al, table2
REAL(KIND=JPRB),DIMENSION(4,17) , PARAMETER :: ZNOPROF=RESHAPE( & 
&  (/ 1.0_JPRB,  2.4_JPRB,   0.2_JPRB,  0.6_JPRB , & 
&     2.1_JPRB,  5.0_JPRB,   0.5_JPRB,  1.5_JPRB , &
&     3.9_JPRB,  7.4_JPRB,   0.6_JPRB,  2.9_JPRB , &
&     5.8_JPRB,  9.3_JPRB,   1.4_JPRB,  4.3_JPRB , &
&     7.7_JPRB, 10.6_JPRB,   2.7_JPRB,  5.4_JPRB , &
&     9.3_JPRB, 11.4_JPRB,   4.0_JPRB,  6.7_JPRB , &
&    10.5_JPRB, 11.5_JPRB,   5.0_JPRB,  7.7_JPRB , &
&    11.0_JPRB, 11.0_JPRB,   6.2_JPRB,  8.5_JPRB , &
&    11.0_JPRB,  9.9_JPRB,   8.6_JPRB,  9.6_JPRB , &
&    10.4_JPRB,  8.3_JPRB,  10.3_JPRB, 10.2_JPRB , &
&     9.2_JPRB,  6.3_JPRB,  11.6_JPRB, 10.5_JPRB , &
&     7.5_JPRB,  4.2_JPRB,  12.4_JPRB, 10.2_JPRB , &
&     5.5_JPRB,  2.2_JPRB,  12.7_JPRB,  8.2_JPRB , &
&     3.4_JPRB,  0.5_JPRB,  12.4_JPRB,  6.5_JPRB , &
&     1.5_JPRB,  0.0_JPRB,   7.6_JPRB,  4.5_JPRB , &
&     0.2_JPRB , 0.0_JPRB,   3.0_JPRB,  2.2_JPRB , &
&     0.0_JPRB , 0.0_JPRB,   0.8_JPRB,  0.5_JPRB   /),(/4,17/))


#include "fcttre.func.h"
!#include "abor1.intfb.h"

!----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CULIGHT',0,ZHOOK_HANDLE)
ASSOCIATE(LCHEM_CSHAPE=>YRCHEM%LCHEM_CSHAPE)

LLTEST=.FALSE.
LLCSHAPE=LCHEM_CSHAPE
!LLCSHAPE=.TRUE.

! scaling factor for reducing NOx lightning. ZLI_SCAL=1.0 seems to lead to too high 
! NOx emissions (~8.5 Tg N). Scaling by factor 0.6 to optimize to 5. Tg N/yr   
! Value for Meijer Scheme   
! old figure
!ZLI_SCAL = 0.6 
! updated scheme with same ic and ctg effectivity
ZLI_SCAL = 1.65_JPRB 

!----------------------------------------------------------------------
!     0.           INITIALIZE CONSTANTS AND FIELDS
!----------------------------------------------------------------------

Z1G=1.0_JPRB/RG
ZGEO2KM=0.001_JPRB*Z1G

! Initializations
PLIGH_TOT(:)=0.0_JPRB
PLIGH_CTG(:)=0.0_JPRB
PCTOPH(:)=-99.0_JPRB
PPRECMX(:)=0.0_JPRB
PICE(:)=0.0_JPRB
PCDEPTH(:)=-99.0_JPRB
PWMFU(:)=-99.0_JPRB
PNOEMI(:,:)=0.0_JPRB
PNOEMI2D(:)=0.0_JPRB

! grid box size in km**2 
 ZAREA(KIDIA:KFDIA)=1.0E-6*4.0_JPRB*RPI*RA*RA*PGAW(KIDIA:KFDIA)
! see Allen and Pickering JGR, 2002, 2.0 x 2.5 reference grid box 
 ZAREA_REF=(20000.0/FLOAT(90))*(20000.0/FLOAT(72)) 

!----------------------------------------------------------------------
!     1.           CALCULATE LIGHTNING FLASH RATES
!----------------------------------------------------------------------

DO JL=KIDIA,KFDIA

  IF (LDCUM(JL) .AND. KCTOP(JL) >= 1 .AND. KCTOP(JL) <= KLEV) THEN

! Compute lightning occurrences only if cloud base height is below 
! 4 km and if convective precipitation is present at least at one level
! between cloud base and cloud top.

      ZBASHG =(PAPHIF(JL,KCBOT(JL))-PAPHIF(JL,KLEV))*ZGEO2KM
      PPRECMX(JL)=MAXVAL(PFPLCL(JL,KCTOP(JL):KCBOT(JL))+PFPLCN(JL,KCTOP(JL):KCBOT(JL)))
! naj is this cloud base <  4 km OK for TM5's and MOZART's parameterisations ?
      IF (ZBASHG < (4.0_JPRB/RPLRG) .AND. PPRECMX(JL) > 1.E-10_JPRB) THEN
        IFREEZ=-1
        IFREEZ24=-1
        IFREEZ15=-1
        DO JK=KLEV,1,-1
          IF (PT(JL,JK) <= RTT .AND. IFREEZ == -1) IFREEZ=JK  ! below 0C
          IF (PT(JL,JK) <= RTT - 25.0_JPRB  .AND. IFREEZ24 == -1) IFREEZ24=JK ! below -25C
          IF (PT(JL,JK) <= RTT - 15.0_JPRB  .AND. IFREEZ15 == -1) IFREEZ15=JK ! below -15C
        ENDDO

! Diagnose updraft velocity for lightning formulae.

        PWMFU(JL)=0.0_JPRB
        ZDEPTH=0.0_JPRB
        DO JK=KCTOP(JL),KCBOT(JL)
          IF (PMFU(JL,JK) > 0.0_JPRB) THEN
            ZRHO=PAP(JL,JK)/(RD*PT(JL,JK))
            ZDEPTH=ZDEPTH+(PAPHI(JL,JK-1)-PAPHI(JL,JK))
            PWMFU(JL)=PWMFU(JL)+PMFU(JL,JK)*(PAPHI(JL,JK-1)-PAPHI(JL,JK))/ZRHO
          ENDIF
        ENDDO
        IF (ZDEPTH > 0.0_JPRB) THEN
          PWMFU(JL)=PWMFU(JL)/ZDEPTH
        ELSE
          PWMFU(JL)=-99.0_JPRB
        ENDIF
        ZDEPTH=ZDEPTH*1000._JPRB/RG

! Total convective cloud ice.

        DO JK=1,KLEV
          PICE(JL) = PICE(JL) &
           & + MAX(0.0_JPRB,PLU(JL,JK)*(1.0_JPRB-FOEALFCU(PT(JL,JK)))) &
           & * (PAPH(JL,JK)-PAPH(JL,JK-1))*Z1G
        ENDDO

! -----------------------------------------------------------------------
! TOTAL LIGHTNING FREQUENCY AS A FUNCTION OF CONVECTIVE COLD CLOUD DEPTH,
! CONVECTIVE CLOUD ICE AND MEAN VERTICAL MASS FLUX. 
! Inspired from Kurz and Grewe (2002).
! -----------------------------------------------------------------------

! Total cloud depth

        PCTOPH(JL)=MAX((PAPHIF(JL,KCTOP(JL))-PAPHIF(JL,KCBOT(JL)))*ZGEO2KM,0.0_JPRB)

! Cold cloud depth

        PCDEPTH(JL)=MAX((PAPHIF(JL,KCTOP(JL))-PAPHIF(JL,IFREEZ))*ZGEO2KM,0.0_JPRB)
        PCDEPTH(JL)=MIN(PCDEPTH(JL),PCTOPH(JL))

! Lightning rate

        IF (KMODE == 1 ) THEN
!        PL seems TechMemo code
           IF (PCDEPTH(JL) > 1.0_JPRB .AND. (PCTOPH(JL)-PCDEPTH(JL)) > 0.5_JPRB .AND. &
             & PWMFU(JL) > 0.0_JPRB) THEN
            IF (LDLAND(JL)) THEN
               PLIGH_TOT(JL)=3.1E-01_JPRB*PICE(JL)*PWMFU(JL)*PCDEPTH(JL)
             ELSE
               PLIGH_TOT(JL)=1.3E-02_JPRB*PICE(JL)*PWMFU(JL)*PCDEPTH(JL)
             ENDIF
           ENDIF
        ENDIF

        IF (KMODE == 2 ) THEN
!       PL was commented out 
           IF (PCDEPTH(JL) > 1.0_JPRB .AND. (PCTOPH(JL)-PCDEPTH(JL)) > 0.7_JPRB .AND. &
              & PCTOPH(JL) > 5.0_JPRB .AND. PWMFU(JL) > 0.05_JPRB) THEN
              IF (LDLAND(JL)) THEN
                PLIGH_TOT(JL)=6.5E-01_JPRB*PICE(JL)*PWMFU(JL)*PCDEPTH(JL)
              ELSE
                PLIGH_TOT(JL)=8.0E-02_JPRB*PICE(JL)*PWMFU(JL)*PCDEPTH(JL)
              ENDIF
            ENDIF
        ENDIF
 
        IF ( KMODE ==3 ) THEN
!       PL version in code as is 
            IF (PCDEPTH(JL) > 1.0_JPRB .AND. (PCTOPH(JL)-PCDEPTH(JL)) > 0.7_JPRB .AND. &
              & PCTOPH(JL) > 5.0_JPRB .AND. PWMFU(JL) > 0.05_JPRB) THEN
             IF (LDLAND(JL)) THEN
               PLIGH_TOT(JL)=4.5E-03_JPRB*(PICE(JL)*PCDEPTH(JL))**2.0_JPRB*PWMFU(JL)**0.5_JPRB
             ELSE
               PLIGH_TOT(JL)=6.6E-04_JPRB*(PICE(JL)*PCDEPTH(JL))**2.0_JPRB*PWMFU(JL)**0.5_JPRB
             ENDIF
           ENDIF
        ENDIF 

        IF ( KMODE == 4 ) THEN
 !       TM5 Meijer 2001
           IF ( PCTOPH(JL) > 5.0_JPRB .AND. IFREEZ24 > 0 ) THEN
              IF (LDLAND(JL)) THEN
                PLIGH_TOT(JL)= 5.0_JPRB * 4.0E6 * PFPLCL(JL,KLEV) * 1.0E-9 * RDAYI 
              ELSE
                PLIGH_TOT(JL)= 0.1_JPRB * (5.0_JPRB * 4.0E6 * PFPLCL(JL,KLEV) * 1.0E-9  * RDAYI) 
              ENDIF
            ENDIF
         ENDIF 
         IF ( KMODE == 5 ) THEN
 !        Price and Rind 1993 as coded in mozart/ Base/mo_hook.F90 
 !        flash rate in flashes / min        -> convert to /(day*km2)
            IF ( IFREEZ > 0 ) THEN
               IF (LDLAND(JL)) THEN
                  PLIGH_TOT(JL)= 3.44E-5 * PCTOPH(JL)**4.9_JPRB * (24.0_JPRB * 60.0_JPRB / ZAREA(JL)) 
                 ELSE
                   PLIGH_TOT(JL)= 6.4E-4 * PCTOPH(JL)**1.73_JPRB * (24.0_JPRB * 60.0_JPRB / ZAREA(JL))  
                ENDIF
            ENDIF  
         ENDIF 

! Cloud-to-ground lightning frequency as a function of depth of cloud
! cold sector (if higher than 5.5 km and less than 14 km).

         IF (PCDEPTH(JL) > 5.5_JPRB .AND. PCDEPTH(JL) < 14.0_JPRB) THEN
            ZPCTG = 1.0_JPRB / &
              &   (0.021_JPRB*(PCDEPTH(JL)**4.0_JPRB) & 
              &  - 0.648_JPRB*(PCDEPTH(JL)**3.0_JPRB) &
              &  + 7.49_JPRB*(PCDEPTH(JL)**2.0_JPRB) &
              &  - 36.54_JPRB*PCDEPTH(JL) &
              &  + 64.09_JPRB)
             PLIGH_CTG(JL)=ZPCTG*PLIGH_TOT(JL)
          ELSE
            PLIGH_CTG(JL)=PLIGH_TOT(JL) 
         ENDIF

!       NO emissions for TM5 scheme 
        IF (  PLIGH_CTG(JL) > 0.0_JPRB  ) THEN
!         flash energy - intra cloud 6.7e8 J, cloud to ground 6.7e8 J J/km2/day 
          ZEN_CG =   PLIGH_CTG(JL) * 6.7E8       
          ZEN_IC =  (PLIGH_TOT(JL) - PLIGH_CTG(JL) )  * 6.7E8      

!         flash NO production is 10e16 molecules NO/J 
!         #NO/km**2/day  
!         is this factor correct ??, Meijer says 1.0e16
          ZNO_CG = 1.0E17 * ZEN_CG 
          ZNO_IC = 1.0E17 * ZEN_IC 
!         convert to kg / m2 / s 
          ZNO_CG = ZLI_SCAL* ( 0.0300061_JPRB  * ZNO_CG / RNAVO ) /( RDAYI * 1.0E6 ) 
          ZNO_IC = ZLI_SCAL* ( 0.0300061_JPRB  * ZNO_IC / RNAVO ) /( RDAYI * 1.0E6 )
          PNOEMI2D(JL) = ZNO_IC +  ZNO_CG 
!        distribute vertically    
!        DISTRIBUTION of LNOx over the COLUMNi - according to TM5
!         assume all IC-LNO and 70% of CG-LNOx betweem t=-15 and cloudtop;
!         assume                 10% of CG-LNOx between EARTH SURFACE and t=-15
!         assume                 20% of CG-LNOx in BOUNDARY LAYER
!         
! - LNO within one of these three regions is distributed proportional to the mass of each layer.
!                      
         IF ( LLCSHAPE ) THEN 
!          distribute all IC-LNO and 70% of CG-LNOx betweem t=-15 and cloudtop;
 
          ZNO = ZNO_IC + 0.7 * ZNO_CG
!        some checks for IFREEZ15 == -1 or above KCTOP 
          IF ( IFREEZ15 < 0 ) IFREEZ15 = KCTOP(JL)
          IF ( IFREEZ15 < KCTOP(JL) ) IFREEZ15 = KCTOP(JL)
          ZDELPC=PAPH(JL,IFREEZ15 ) - PAPH(JL,KCTOP(JL) - 1) 
          DO JK= IFREEZ15, KCTOP(JL), -1 
            PNOEMI(JL, JK) =  PNOEMI(JL, JK) +  ZNO * (PAPH(JL,JK) - PAPH(JL,JK-1)) / ZDELPC
          ENDDO
!         distributing 10% of CG LNOx between EARTH SURFACE and t=-15
          ZNO = 0.1 * ZNO_CG
          ZDELPC=PAPH(JL,KLEV) - PAPH(JL,IFREEZ15-1) 
          DO JK= KLEV, IFREEZ15, -1 
            PNOEMI(JL, JK) =  PNOEMI(JL, JK) + ZNO * (PAPH(JL,JK ) - PAPH(JL,JK - 1)) / ZDELPC
          ENDDO
!         distributing 20% of CG LNOx in lowest 10 levels 
          ZNO = 0.2 * ZNO_CG
          ZDELPC=PAPH(JL,KLEV) - PAPH(JL,KLEV - 10 - 1) 
          DO JK= KLEV, KLEV-10, -1 
            PNOEMI(JL, JK) =  PNOEMI(JL, JK) + ZNO * (PAPH(JL,JK ) - PAPH(JL,JK - 1)) / ZDELPC
          ENDDO
       ELSE

! use Ott et al , 2010, distribution
! profile type according to latitude
        ZLAT=(180.0_JPRB/RPI)*PGELAT(JL)
! mid-lats
         IF (ABS(ZLAT) >= 35.0_JPRB  ) ISURF = 2_JPIM
! subtropics 
         IF ( ABS(ZLAT) > 20.0_JPRB .AND. ABS(ZLAT) < 35.0_JPRB  ) ISURF = 1_JPIM
! tropics 
         IF ( ABS(ZLAT) <= 20.0_JPRB ) THEN
           ISURF = 4_JPIM 
           IF (LDLAND(JL)) ISURF = 3_JPIM
         ENDIF

! loop over 1km layers to 17 km
          IL1=KLEV
          ZSCALE=0.0_JPRB
!          ZTEST=0.0_JPRB  
          DO IHKM = 1, 17 
           ZASL =  FLOAT(IHKM)*1000.0_JPRB + (PAPHI(JL,KLEV))/RG ! in m
           IX=MINLOC( ABS( PAPHIF(JL,1:KLEV)/RG - ZASL ))
           IL2=IX(1)
           ZDELH=PAPHI(JL,IL2-1) - PAPHI(JL,IL1)
           ZNO=ZNOPROF(ISURF, IHKM) *  PNOEMI2D(JL)*0.01_JPRB
           DO JK = IL2, IL1 
             ZSCALE = ZSCALE + ZNOPROF(ISURF, IHKM)*0.01_JPRB*(PAPHI(JL,JK-1) - PAPHI(JL,JK)) / ZDELH
             PNOEMI(JL, JK)  = ZNO *  (PAPHI(JL,JK-1 ) - PAPHI(JL,JK)) / ZDELH
!             ZTEST=ZTEST+ PNOEMI(JL, JK) 
!             print*,IL1, IL2, ZNOPROF(ISURF, IHKM)*0.01_JPRB, ZSCALE, PNOEMI2D(JL),  PNOEMI(JL, JK) , ZTEST   
           ENDDO
           IL1 = IL2-1_JPIM
         ENDDO
         PNOEMI(JL, 1:KLEV) = PNOEMI(JL, 1:KLEV) * ZSCALE  
       ENDIF 
!     test vertical sum
      IF (LLTEST) THEN
        ZTEST=0.0_JPRB  
          DO JK=1,KLEV
            ZTEST=ZTEST+ PNOEMI(JL, JK) 
          ENDDO
          IF (ABS( 2.0_JPRB *(ZTEST - PNOEMI2D(JL))/(ZTEST + PNOEMI2D(JL))) > 0.001 ) THEN
          WRITE(*,*) ' ERROR IN VERTICAL DISTRIBUTION OF LIGHTNING ',ZTEST, PNOEMI2D(JL)
!          CALL ABOR1(' ERROR IN VERTICAL DISTRIBUTION OF LIGHTNING ')
         ENDIF 
       ENDIF          
      ENDIF
    ENDIF
  ENDIF
ENDDO
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CULIGHT',1,ZHOOK_HANDLE)
END SUBROUTINE CULIGHT
