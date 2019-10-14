SUBROUTINE DPRECIPS_XFU(KIDIA,KFDIA,KLON,KDTPREC,PDPRECIPS,PXPTYPE,PXPTYPESEV)

!**** *DPRECIPS*   -  Compute precipitation type diagnostic

!     Purpose.
!     --------
!           Compute precipitation type diagnostics for fullpos 

!**   Interface.
!     ----------
!        *CALL* *DPRECIPSFP(...)

!        Explicit arguments :
!        --------------------
!----
! 0D :
!----
! KIDIA, KFDIA : START/END OF HORIZONTAL LOOP  (IST,IEND IN *CPG*).
! KLON : HORIZONTAL DIMENSION                  (ILONMNH IN *APL_AROME*)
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
!    9: graupe    / gresil
!   10: hail      / grele
!   11: drizzle/ bruine
!   12: freezing drizzle / bruine verglacante
!  193: moist snow / neige mouillee
!  201: Pluie intermittente
!  205: Neige sèche intermittente
!  206: Neige humide intermittente
!  207: Pluie et neige mêlées intermittentes
!  213: Neige mouillée intermittente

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
!      Original : 2018-09-14

!     Modifications.
!     --------------
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK
USE YOMLUN   , ONLY : NULOUT

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA
INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA
INTEGER(KIND=JPIM),INTENT(IN)    :: KLON
INTEGER(KIND=JPIM),INTENT(IN)    :: KDTPREC
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDPRECIPS(KLON,KDTPREC)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PXPTYPE(KLON)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PXPTYPESEV(KLON)

LOGICAL, DIMENSION(KLON) :: MASK3, MASK5, MASK6, MASK7, MASK8, MASK9
LOGICAL, DIMENSION(KLON) :: MASK10, MASK12, MASK1, MASK11, MASK193
INTEGER (KIND=JPIM):: JLON, JPREC, ITYPE, INBMAX
INTEGER (KIND=JPIM):: IDPRECIPS(KLON,11),INDTOT(KLON),IND(KLON)
INTEGER (KIND=JPIM):: ITYPEMAJ(KLON),ITYPESEV(KLON)
INTEGER(KIND=JPIM ):: INDPTYPE(11)
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!     ------------------------------------------------------------------


!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('DPRECIPS_XFU',0,ZHOOK_HANDLE)


IDPRECIPS(:,:)=0_JPIM
INDPTYPE(1)=1
INDPTYPE(2)=3
INDPTYPE(3)=5
INDPTYPE(4)=6
INDPTYPE(5)=7
INDPTYPE(6)=8
INDPTYPE(7)=9
INDPTYPE(8)=10
INDPTYPE(9)=11
INDPTYPE(10)=12
INDPTYPE(11)=193
!
!most frequent ptype
DO JLON=KIDIA,KFDIA
  DO JPREC=1,KDTPREC
    DO ITYPE=1,11
      IF (PDPRECIPS(JLON,JPREC)==FLOAT(INDPTYPE(ITYPE))) THEN
        IDPRECIPS(JLON,ITYPE)=IDPRECIPS(JLON,ITYPE)+1_JPIM
      ENDIF
    ENDDO
  ENDDO
ENDDO

INDTOT(:)=0_JPIM
IND(:)=0_JPIM
DO JLON=KIDIA,KFDIA
  INBMAX=0
  DO ITYPE=1,11
    IF (IDPRECIPS(JLON,ITYPE)>INBMAX) THEN
      IND(JLON)=INDPTYPE(ITYPE)
      INBMAX=IDPRECIPS(JLON,ITYPE) 
    ENDIF
    INDTOT(JLON)=INDTOT(JLON)+IDPRECIPS(JLON,ITYPE)
  ENDDO
ENDDO

!initialisation to dominant type
ITYPEMAJ(:)=IND(:)
!set to 0 when only 1/12 NDTPERIOD is concerned by precipitations
WHERE (INDTOT(:) < INT(FLOAT(KDTPREC)/12._JPRB).AND.ITYPEMAJ(:)/=10_JPIM) 
  ITYPEMAJ(:)=0_JPIM
ELSEWHERE 
  WHERE (INDTOT(:)<=INT(FLOAT(KDTPREC)*5._JPRB/6._JPRB).AND.IND(:)==1_JPIM)
    ITYPEMAJ(:)=201_JPRB
  ELSEWHERE (INDTOT(:)<=INT(FLOAT(KDTPREC)*5._JPRB/6._JPRB).AND.IND(:)==7_JPIM)
    ITYPEMAJ(:)=207_JPRB
  ELSEWHERE (INDTOT(:)<=INT(FLOAT(KDTPREC)*5._JPRB/6._JPRB).AND.IND(:)==193_JPIM)
    ITYPEMAJ(:)=213_JPRB
  ELSEWHERE (INDTOT(:)<=INT(FLOAT(KDTPREC)*5._JPRB/6._JPRB).AND.IND(:)==6_JPIM)
    ITYPEMAJ(:)=206_JPRB
  ELSEWHERE (INDTOT(:)<=INT(FLOAT(KDTPREC)*5._JPRB/6._JPRB).AND.IND(:)==5_JPIM)
    ITYPEMAJ(:)=205_JPRB
  ENDWHERE
ENDWHERE


!most dangerous ptype
!look where each type is present at least one time step
ITYPESEV(:)=0_JPIM
DO JLON=KIDIA,KFDIA
  MASK1(JLON)=ANY(PDPRECIPS(JLON,:)==1_JPIM)
  MASK3(JLON)=ANY(PDPRECIPS(JLON,:)==3_JPIM)
  MASK5(JLON)=ANY(PDPRECIPS(JLON,:)==5_JPIM)
  MASK6(JLON)=ANY(PDPRECIPS(JLON,:)==6_JPIM)
  MASK7(JLON)=ANY(PDPRECIPS(JLON,:)==7_JPIM)
  MASK8(JLON)=ANY(PDPRECIPS(JLON,:)==8_JPIM)
  MASK9(JLON)=ANY(PDPRECIPS(JLON,:)==9_JPIM)
  MASK10(JLON)=ANY(PDPRECIPS(JLON,:)==10_JPIM)
  MASK11(JLON)=ANY(PDPRECIPS(JLON,:)==11_JPIM)
  MASK12(JLON)=ANY(PDPRECIPS(JLON,:)==12_JPIM)
  MASK193(JLON)=ANY(PDPRECIPS(JLON,:)==193_JPIM)
ENDDO

!initialisation of most dangerous  ptype
!ordering important : from less dangerous to most dangerous
WHERE (MASK11(:)) ITYPESEV(:)=11_JPIM
WHERE (MASK1(:)) ITYPESEV(:)=1_JPIM
WHERE (MASK7(:)) ITYPESEV(:)=7_JPIM
WHERE (MASK8(:)) ITYPESEV(:)=8_JPIM
WHERE (MASK9(:)) ITYPESEV(:)=9_JPIM
WHERE (MASK5(:)) ITYPESEV(:)=5_JPIM
WHERE (MASK6(:)) ITYPESEV(:)=6_JPIM
WHERE (MASK193(:)) ITYPESEV(:)=193_JPIM
WHERE (MASK10(:)) ITYPESEV(:)=10_JPIM
WHERE (MASK12(:)) ITYPESEV(:)=12_JPIM
WHERE (MASK3(:)) ITYPESEV(:)=3_JPIM


!set to 0 when only 1/12 NDTPERIOD is concerned by precipitations (except for hail)
WHERE (INDTOT(:) < INT(FLOAT(KDTPREC)/12._JPRB).AND.ITYPESEV(:)/=10_JPIM) 
  ITYPESEV(:)=0_JPIM
ELSEWHERE 
!set showers type
  WHERE (INDTOT(:)<=INT(FLOAT(KDTPREC)*5._JPRB/6._JPRB).AND.ITYPESEV(:)==1_JPIM)
    ITYPESEV(:)=201_JPIM
  ELSEWHERE (INDTOT(:)<=INT(FLOAT(KDTPREC)*5._JPRB/6._JPRB).AND.ITYPESEV(:)==7_JPIM)
    ITYPESEV(:)=207_JPIM
  ELSEWHERE (INDTOT(:)<=INT(FLOAT(KDTPREC)*5._JPRB/6._JPRB).AND.ITYPESEV(:)==193_JPIM)
    ITYPESEV(:)=213_JPIM
  ELSEWHERE (INDTOT(:)<=INT(FLOAT(KDTPREC)*5._JPRB/6._JPRB).AND.ITYPESEV(:)==6_JPIM)
    ITYPESEV(:)=206_JPIM
  ELSEWHERE (INDTOT(:)<=INT(FLOAT(KDTPREC)*5._JPRB/6._JPRB).AND.ITYPESEV(:)==5_JPIM)
    ITYPESEV(:)=205_JPIM
  ENDWHERE
ENDWHERE


DO JLON=KIDIA,KFDIA
  PXPTYPE(JLON)=FLOAT(ITYPEMAJ(JLON))
  PXPTYPESEV(JLON)=FLOAT(ITYPESEV(JLON))
ENDDO  


IF (LHOOK) CALL DR_HOOK('DPRECIPS_XFU',1,ZHOOK_HANDLE)
END SUBROUTINE DPRECIPS_XFU
