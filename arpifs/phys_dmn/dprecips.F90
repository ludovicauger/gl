SUBROUTINE DPRECIPS(YDPRECIPS,KIDIA,KFDIA,KLON,KLEV,POROG,PCLSTPW,PDIAGH,PZZF,PDZZ,PTPW,&
        &PQCM,PFPLSL,PFPLSN,PFPLSG,PDPRECIPS)

!**** *DPRECIPS*   -  Compute precipitation type diagnostic

!     Purpose.
!     --------
!           Compute precipitation type diagnostic (PDPRECIPS), each time step 

!**   Interface.
!     ----------
!        *CALL* *DPRECIPS(...)

!        Explicit arguments :
!        --------------------
!----
! 0D :
!----
! KIDIA, KFDIA : START/END OF HORIZONTAL LOOP  (IST,IEND IN *CPG*).
! KLON : HORIZONTAL DIMENSION                  (KLON IN *APL_AROME*)
! KLEV : END OF VERTICAL LOOP AND VERTICAL DIMENSION(NFLEVG IN *CPG*)
!----
! 1D :
!----
! POROG      :  OROGRAPHY (m)  
! PCLSTPW : 2m T'w
! PGIAGH : Hail diagnostic
!----
! 2D :
!----
! PZZF : Full levels height (in m)
! PDZZ : Full levels depth (in m)
! PTPW : T'w 3D field
! PQCM        : SPECIFIC HUMIDITY OF CLOUD WATER
! PFPLSL      : SURFACE PRECIPITATION FLUX LIQUID
! PFPLSN      : SURFACE PRECIPITATION FLUX SNOW
! PFPLSG      : SURFACE PRECIPITATION FLUX GRAUPEL
! ------
! INOUT :
! ------
! PDPRECIPS   : precipitation type diagnostic :
!    0: no precipitation
!    1: rain   / pluie
!    3: freezing rain / pluie verglacante
!    5: dry snow / neige seche 
!    6: wet snow / neige humide
!    7: rain now mixture / pluie et neige melees
!    8: ice pellets/ granules de glace
!    9: graupel   / gresil
!   10: hail      / grele
!   11: drizzle/ bruine
!   12: freezing drizzle / bruine verglacante
!  193: moist snow / neige mouillee
!                                 
!        Implicit arguments :
!        --------------------
!        COMMON YOMDPRECIPS

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        Documentation ARPEGE/AROME

!     Authors.
!     -------
!      I.Etchevers Y. Seity.
!      Original : 2018-07-17

!     Modifications.
!     --------------
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK
USE YOMDPRECIPS  , ONLY : TDPRECIPS

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TDPRECIPS), INTENT(IN), TARGET ::  YDPRECIPS

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA
INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA
INTEGER(KIND=JPIM),INTENT(IN)    :: KLON
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROG(KLON)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLSTPW(KLON)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDIAGH(KLON)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PZZF(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDZZ(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTPW(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQCM(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFPLSL(KLON)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFPLSN(KLON)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFPLSG(KLON)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDPRECIPS(KLON)


INTEGER (KIND=JPIM):: JLON, JLEV, JL
INTEGER (KIND=JPIM)::ITOP(KLON),JLEVM1(KLON),JJLEVM1(KLON),I1(KLON), I2(KLON)
REAL(KIND=JPRB) :: ZHOOK_HANDLE,ZZ,ZALPHA
REAL(KIND=JPRB) :: ZRATIO(KLON),ZLIQ(KLON),ZPROFNEG(KLON)
REAL(KIND=JPRB) :: ZICE(KLON),ZTOT(KLON)
REAL(KIND=JPRB) :: ZAPOS(KLON),ZANEG(KLON),ZDCLWC(KLON)
!     ------------------------------------------------------------------


!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('DPRECIPS',0,ZHOOK_HANDLE)

ASSOCIATE(HDPRECIPS=>YDPRECIPS%HDPRECIPS, HDCLWC=>YDPRECIPS%HDCLWC, &
 & RDHAIL1=>YDPRECIPS%RDHAIL1, RDHAIL2=>YDPRECIPS%RDHAIL2, &
 & RDSEUIL1=>YDPRECIPS%RDSEUIL1, RDSEUIL2=>YDPRECIPS%RDSEUIL2, RDSEUIL3=>YDPRECIPS%RDSEUIL3, &
 & RDSEUIL4=>YDPRECIPS%RDSEUIL4, RDSEUIL5=>YDPRECIPS%RDSEUIL5, RDCLWC=>YDPRECIPS%RDCLWC, &
 & RPRECSEUIL=>YDPRECIPS%RPRECSEUIL, RHTOP=>YDPRECIPS%RHTOP,RTPW=>YDPRECIPS%RTPW,  &
 & RAWARM=>YDPRECIPS%RAWARM, RACOLD=>YDPRECIPS%RACOLD )

!     -------------------
!*       0.    Initialisations
!     -------------------

DO JLON=KIDIA,KFDIA
  ZLIQ(JLON)=MAX(PFPLSL(JLON),0._JPRB)
  ZICE(JLON)=MAX(PFPLSN(JLON),0._JPRB)+MAX(PFPLSG(JLON),0._JPRB)
  ZTOT(JLON)=ZLIQ(JLON)+ZICE(JLON)
  ZTOT(JLON)=MAX(ZTOT(JLON),1.E-8_JPRB)
  ZRATIO(JLON)=ZLIQ(JLON)/ZTOT(JLON)
ENDDO
!calcul indice de premier niveau > 4000m au dessus du sol
ITOP(:)=1._JPIM
DO JLEV=KLEV,1,-1
  DO JLON=KIDIA,KFDIA
    ITOP(JLON)=MAX(ITOP(JLON),JLEV*INT(MAX(0._JPRB,SIGN(1._JPRB,PZZF(JLON,JLEV)-RHTOP-POROG(JLON)))))
  ENDDO
ENDDO

!calcul indice de premier niveau au dessus du sol ou T'w > 0°C
I1(:)=1._JPIM
DO JLON=KIDIA,KFDIA
  DO JLEV=KLEV,ITOP(JLON),-1
    I1(JLON)=MAX(I1(JLON),JLEV*INT(MAX(0._JPRB,SIGN(1._JPRB,PTPW(JLON,JLEV)-273.15))))
  ENDDO
ENDDO

!calcul indice de premier niveau au dessus de I1 ou T'w < 0°C
I2(:)=1._JPIM
DO JLON=KIDIA,KFDIA
  DO JLEV=I1(JLON),ITOP(JLON),-1
    I2(JLON)=MAX(I2(JLON),JLEV*INT(MAX(0._JPRB,SIGN(1._JPRB,273.15-PTPW(JLON,JLEV)))))
  ENDDO
ENDDO


!recherche des PTPW < 273.15 entre ITOP et KLEV et calcul des aires 
ZPROFNEG(:)=0._JPRB
ZANEG(:)=0._JPRB
ZAPOS(:)=0._JPRB

DO JLON=KIDIA,KFDIA
  DO JLEV=KLEV,ITOP(JLON),-1
    ZPROFNEG(JLON)=ZPROFNEG(JLON)+MAX(0._JPRB,SIGN(1._JPRB,PTPW(JLON,JLEV)-273.15_JPRB))
  ENDDO
ENDDO

DO JLON=KIDIA,KFDIA
  DO JLEV=KLEV,MIN(I1(JLON)+1,KLEV),-1
    ZANEG(JLON)=ZANEG(JLON)+PDZZ(JLON,JLEV)*(273.15_JPRB-PTPW(JLON,JLEV))
  ENDDO
ENDDO

DO JLON=KIDIA,KFDIA
  DO JLEV=I1(JLON),MIN(I2(JLON)+1,I1(JLON)),-1
     ZAPOS(JLON)=ZAPOS(JLON)+PDZZ(JLON,JLEV)*(PTPW(JLON,JLEV)-273.15)
  ENDDO
ENDDO

!recherche indices puis calcul du qc(HDCLWC) 
JLEVM1(:)=0
! Recherche du niveau JLEV juste au dessus de HDCLWC
DO JLEV=KLEV,1,-1
   DO JLON=KIDIA, KFDIA
      ZZ=PZZF(JLON,JLEV) - HDCLWC -POROG(JLON)
      JJLEVM1(JLON)=MAX(0._JPRB,SIGN(1._JPRB,ZZ))*JLEV
      JLEVM1(JLON)=MAX(JJLEVM1(JLON),JLEVM1(JLON))
   ENDDO
ENDDO

DO JLEV=KLEV,1,-1
   DO JLON=KIDIA, KFDIA
     JL=MIN(JLEVM1(JLON),KLEV-1)
     ZALPHA=(HDCLWC+POROG(JLON)-PZZF(JLON,JL+1))/&
        &(PZZF(JLON,JLEVM1(JLON))-PZZF(JLON,JL+1))
     ZDCLWC(JLON)=PQCM(JLON,JL+1) +ZALPHA*(PQCM(JLON,JL)-PQCM(JLON,JL+1))
  ENDDO
ENDDO




!     -------------------
!*       1.    T'w2m < 0 
!     -------------------
! diag freezing drizzle
WHERE (PCLSTPW(:) <= (RTPW-2) .AND. ZPROFNEG(:)==0._JPRB .AND. ZDCLWC(:)<RDCLWC&
           & .AND. ZTOT(:) >= RPRECSEUIL  )
  PDPRECIPS(:)=5._JPRB      !dry snow
ENDWHERE 
WHERE (PCLSTPW(:) > (RTPW-2) .AND.PCLSTPW(:) <=RTPW .AND. ZPROFNEG(:)==0._JPRB&
          & .AND. ZDCLWC(:)<RDCLWC .AND. ZTOT(:) >= RPRECSEUIL )
  PDPRECIPS(:)=6._JPRB    !Wet snow
ENDWHERE 
WHERE (PCLSTPW(:) < RTPW .AND. ZPROFNEG(:)==0._JPRB .AND. ZDCLWC(:)>=RDCLWC&
           & .AND. ZTOT(:) >= RPRECSEUIL )
  PDPRECIPS(:)=12._JPRB      !freezing drizzle
ENDWHERE

!modifs suite proposition de Olivier Laurantin diag freezing rain (version
! simplifiee)
WHERE (PCLSTPW(:) < RTPW .AND. ZPROFNEG(:)>0._JPRB .AND. ZAPOS(:)>=RAWARM &
           &.AND. ZANEG(:)< RACOLD .AND. ZTOT(:) >= RPRECSEUIL )
   PDPRECIPS(:)=3._JPRB     !freezing rain
ENDWHERE 
WHERE (PCLSTPW(:) < RTPW .AND. ZPROFNEG(:)>0._JPRB &
          &.AND. ZANEG(:) >= RACOLD .AND. ZTOT(:) >= RPRECSEUIL)
   PDPRECIPS(:)=8._JPRB     !ice pellets 
ENDWHERE 
WHERE (PCLSTPW(:) < RTPW .AND. ZPROFNEG(:)>0._JPRB .AND. ZAPOS(:)<RAWARM &
           &.AND. ZANEG(:)< RACOLD  .AND. ZTOT(:) >= RPRECSEUIL )
   PDPRECIPS(:)=7._JPRB     !rain snow mixture
ENDWHERE

!     -------------------
!*       2.    T'w2m >= 0 
!     -------------------
WHERE (PCLSTPW(:) >= RTPW .AND. ZRATIO(:) > RDSEUIL4 .AND. ZLIQ(:) > RDSEUIL5 ) 
   PDPRECIPS(:)=1._JPRB    !rain
ENDWHERE 
WHERE (PCLSTPW(:) >= RTPW .AND. ZRATIO(:) > RDSEUIL4 .AND. ZLIQ(:) <= RDSEUIL5&
    & .AND. ZTOT(:) >= RPRECSEUIL) 
   PDPRECIPS(:)=11._JPRB    !Drizzle
ENDWHERE 
WHERE (PCLSTPW(:) >= RTPW .AND. ZRATIO(:) > RDSEUIL3 .AND. ZRATIO(:) <= RDSEUIL4&
    & .AND. ZTOT(:) >= RPRECSEUIL)  
   PDPRECIPS(:)=7._JPRB    !Rain snow mixture
ENDWHERE 
WHERE (PCLSTPW(:) >= RTPW .AND. ZRATIO(:) > RDSEUIL2 .AND. ZRATIO(:) <= RDSEUIL3 & 
    & .AND. ZTOT(:) >= RPRECSEUIL)  
   PDPRECIPS(:)=193._JPRB   !Moist snow
ENDWHERE 
WHERE (PCLSTPW(:) >= RTPW .AND. ZRATIO(:) > RDSEUIL1 .AND. ZRATIO(:) <= RDSEUIL2 & 
    & .AND. ZTOT(:) >= RPRECSEUIL)  
   PDPRECIPS(:)=6._JPRB    !Wet snow
ENDWHERE 
WHERE (PCLSTPW(:) >= RTPW .AND. ZRATIO(:) <= RDSEUIL1 .AND. ZTOT(:) >= RPRECSEUIL) 
   PDPRECIPS(:)=5._JPRB    !Dry snow
ENDWHERE

!     -------------------
!*       3.    Hail
!     -------------------

WHERE (PDIAGH(:) >= RDHAIL1 .AND. PDIAGH(:) < RDHAIL2)
  PDPRECIPS(:)=9._JPRB
ELSEWHERE (PDIAGH(:) >= RDHAIL2 )
  PDPRECIPS(:)=10._JPRB
ENDWHERE

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('DPRECIPS',1,ZHOOK_HANDLE)
END SUBROUTINE DPRECIPS
