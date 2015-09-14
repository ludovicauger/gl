SUBROUTINE SPACONVERT(YDGEOMETRY,YDGFL,YDGFL5,LDMODEL_TO_FILE, YDSPEC)

!**** *SPACONVERT*  - Spectral array conversion

!     Purpose.
!     --------
!        To convert model spectral fields into the fields actually written on file, 
!        and vice-versa.
!        Arpege/Ifs : Vor/Div in model is Psi/Khi in file
!        Aladin     : Vor/Div + mean wind in model is geographical wind in file
!        Both       : NH variables are scaled.
!        Both       : T-RT conversion

!**   Interface.
!     ----------
!        *CALL* *SPACONVERT(LDMODEL_TO_FILE)

!        Explicit arguments :
!        --------------------
!           LDMODEL_TO_FILE : .TRUE. to convert from model to file

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.    
!     ----------    

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        R. El Khatib  *METEO-FRANCE*

!     Modifications.
!     --------------
!   Original : 98-03-30
!   M.Hamrud      01-Oct-2003 CY28 Cleaning
!   M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!   R. El Khatib   08-Dec-2004 upgrade NH fields conversion
!   N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
!   R. El Khatib   04-Sep-2008 T-RT conversion
!   O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!   O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE YOMGFL   , ONLY : TGFL
USE YOMGFL5  , ONLY : TGFL5
USE PARKIND1  ,ONLY : JPRB     ,JPIM
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMCT0   , ONLY : LELAM    ,LNHDYN   ,LSPRT
USE YOMDYNA  , ONLY : LRWSDLR
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=)

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
TYPE(TGFL) , INTENT(INOUT) :: YDGFL
TYPE(TGFL5), INTENT(INOUT) :: YDGFL5
LOGICAL,INTENT(IN)    :: LDMODEL_TO_FILE 
TYPE(SPECTRAL_FIELD), INTENT(INOUT) :: YDSPEC
!     ------------------------------------------------------------------
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "espconvert.intfb.h"
#include "spconvert.intfb.h"
#include "spnh_conv_nhvar.intfb.h"
#include "spnh_conv_prhs.intfb.h"
#include "especrt.intfb.h"
#include "specrt.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SPACONVERT',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

IF (LDMODEL_TO_FILE) THEN
! From model to file :
  IF (LELAM) THEN
!   Convert RT to T if relevent
    IF (LSPRT) THEN
      CALL ESPECRT(YDGEOMETRY,YDGFL,YDGFL5,1)
    ENDIF
!   Scale NH variable AFTER RT->T conversion because it uses T not RT
    IF (LNHDYN) THEN
      CALL SPNH_CONV_NHVAR(YDGEOMETRY,.TRUE.)
      IF (LRWSDLR) CALL SPNH_CONV_PRHS(YDGEOMETRY,.TRUE.)
    ENDIF
!   Convert (vor,div,mean-U,mean-V) to geographical (U,V) at the end
    CALL ESPCONVERT(YDGEOMETRY,.TRUE.)
  ELSE
!   Convert RT to T if relevent
    IF (LSPRT) THEN
      CALL SPECRT(YDGEOMETRY,YDGFL,YDGFL5,1,YDSPEC)
    ENDIF
!   Scale NH variable AFTER RT->T conversion because it uses T not RT
    IF (LNHDYN) THEN
      CALL SPNH_CONV_NHVAR(YDGEOMETRY,.TRUE.)
      IF (LRWSDLR) CALL SPNH_CONV_PRHS(YDGEOMETRY,.TRUE.)
    ENDIF
!   Convert (vor,div) to (psi,khi) at the end
    CALL SPCONVERT(YDGEOMETRY,.TRUE., YDSPEC)
  ENDIF

ELSE
! From file to model :
  IF (LELAM) THEN
!   Convert geographical (U,V) to (vor,div,mean-U,mean-V) first
    CALL ESPCONVERT(YDGEOMETRY,.FALSE.)
!   Unscale NH variable BEFORE T->RT conversion because it uses T not RT
    IF (LNHDYN) THEN
      IF (LRWSDLR) CALL SPNH_CONV_PRHS(YDGEOMETRY,.FALSE.)
      CALL SPNH_CONV_NHVAR(YDGEOMETRY,.FALSE.)
    ENDIF
!   Convert T to RT if relevent
    IF (LSPRT) THEN
      CALL ESPECRT(YDGEOMETRY,YDGFL,YDGFL5,0)
    ENDIF
  ELSE
!   Convert (psi,khi) to (vor,div) first
    CALL SPCONVERT(YDGEOMETRY,.FALSE., YDSPEC)
!   Unscale NH variable BEFORE T->RT conversion because it uses T not RT
    IF (LNHDYN) THEN
      IF (LRWSDLR) CALL SPNH_CONV_PRHS(YDGEOMETRY,.FALSE.)
      CALL SPNH_CONV_NHVAR(YDGEOMETRY,.FALSE.)
    ENDIF
!   Convert T to RT if relevent
    IF (LSPRT) THEN
      CALL SPECRT(YDGEOMETRY,YDGFL,YDGFL5,0,YDSPEC)
    ENDIF
  ENDIF
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SPACONVERT',1,ZHOOK_HANDLE)
END SUBROUTINE SPACONVERT
