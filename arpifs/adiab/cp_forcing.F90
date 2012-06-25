SUBROUTINE CP_FORCING( &
 ! --- INPUT -----------------------------------------------------------------
 & KST,KEND, &
 & PDT, &
 & PFORC, &
 & PUT0, PVT0, PTT0, PQT0, &
 ! --- OUTPUT ----------------------------------------------------------------  
 & PUT1,PVT1,PTT1,PQT1 )

!****CP_FORCING** -  Computes large scale forcing at time t from PFORC
!                    and force u,v,T and/or q at t+1

!     Purpose.
!     --------
!    Add large scale tendencies computed from prescribed 
!    large scale forcing to variables at time t+dt

!    This routine is validated only for SCUM (Single Column Unified Model)

!    The forcing are always computed at time t
!    (i.e. de-centred scheme in 2-TL and centred scheme in 3-TL ;
!    if predictor/corrector is used, the type of scheme change 
!    between predictor and corrector )

!    For each type of forcing (type XXX),
!    if only one forcing is present in PFORC (NXXX_NUM=1),
!    this forcing is applied at each time step
!    If a different forcing is prescibed every NXXX_FREQ or at
!    individual time in NXXX_TIME(NXXX_NUM) (in second), 
!    the forcing at time t is computed
!    by a linear interpolation between the two prescibed forcings 
!    surrounding time t

! For the time being, 3 types of forcing are available 
! (but more may be included easily later ...)

!  Geostrophic forcing (the presciption of a geostrophic wind and
!    a Coriolis parameter is equivalent 
!    to the presciption of a large scale pressure gradient force)

!  Large scale advection of wind

!  Large scale advection of temperature

!  Large scale advection of specific humidity

!**   Interface.
!     ----------
!        *CALL* *CP_FORCING(...)

!        Explicit arguments :
!        --------------------
!         * INPUT:
!        KST       : first element of work
!        KEND      : last element of work
!        PDT       : For a leap-frog scheme (three time level scheme):
!                     'dt' at the first time-step, '2 dt' otherwise.
!                    For a 2TL SL scheme: timestep 'dt'.
!        PFORC     : forcings (the all part of GFL dedicated for forcing)
!        PUT0      : zonal wind at time t
!        PVT0      : meridional wind at time t

!         * OUTPUT:
!        PUT1      : zonal wind at time t+dt
!        PVT1      : meridional wind at time t+dt
!        PTT1      : temperature at time t+dt
!        PQT1      : specific humidity at time t+dt

!        Implicit arguments :   None.
!        --------------------

!     Method.
!     -------
!        See SCUM (Single Column Unified Model) documentation

!     Externals.    None.
!     ----------

!     Reference.
!     ----------
!        See SCUM documentation

!     Author.
!     -------
!        Sylvie Malardel

!     Modifications.
!     --------------
!        Original : 06-06-06
!        E. Bazile and I. Beau 2011-01-18 : Nudging forcing.
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
 
USE YOMDIM   , ONLY : NFLEVG ,NPROMA
USE YOM_YGFL , ONLY : NGFL_FORC
USE YOMRIP   , ONLY : RSTATI
USE YOMPHY2  , ONLY : TSPHY
USE YOMTOPH  , ONLY : NTRELAXT, NTRELAXQ, NTRELAXU

USE YOMLSFORC

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDT
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFORC(NPROMA,NFLEVG,NGFL_FORC) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT0(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT0(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQT0(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUT1(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVT1(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTT1(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQT1(NPROMA,NFLEVG)

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JROF, JLEV,JT  
INTEGER(KIND=JPIM) ::  IINDECH, IINDA, IINDB                              
REAL(KIND=JPRB)    :: ZA, ZB, ZINT, ZSTATI
REAL(KIND=JPRB)    :: ZFU(NPROMA,NFLEVG),ZFV(NPROMA,NFLEVG)
REAL(KIND=JPRB)    :: ZFT(NPROMA,NFLEVG),ZFQ(NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!     ------------------------------------------------------------------
#include "abor1.intfb.h"
#include "wrscmr.intfb.h"
!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CP_FORCING',0,ZHOOK_HANDLE)
ZSTATI=RSTATI-TSPHY*0.5_JPRB
!     ------------------------------------------------------------------

!*  Geostrophic forcing
!     ------------------- 

IF(LGEOST_UV_FRC) THEN

  IF (NGEOST_U_NUM == 1) THEN
    ! Constant forcing
    ! Zonal componant
    IINDA = NGEOST_U_DEB
    DO JROF=KST,KEND
      DO JLEV=1,NFLEVG
        ZFU(JROF,JLEV) = PFORC(JROF,JLEV,IINDA)
        PVT1(JROF,JLEV)=PVT1(JROF,JLEV)-RCORIO_FORC*(PUT0(JROF,JLEV)-ZFU(JROF,JLEV))*PDT
      ENDDO
    ENDDO

  ELSEIF (NGEOST_U_NUM > 1) THEN

    IF (NGEOST_UV_FREQ/=999) THEN
    ! forcing are known with a constant time interval
    ! from the beginning to the end of the simulation
    ! time interpolation of the two forcings surrounding time t
    IINDECH= INT(ZSTATI / NGEOST_UV_FREQ)
    IINDA = NGEOST_U_DEB + IINDECH
    IINDB = NGEOST_U_DEB + IINDECH+1

    DO JROF=KST,KEND
      DO JLEV=1,NFLEVG
        ZA = ( PFORC(JROF,JLEV,IINDB)-PFORC(JROF,JLEV,IINDA) ) &
         &   / REAL(NGEOST_UV_FREQ,JPRB)
        ZB = PFORC(JROF,JLEV,IINDA)
        ZFU(JROF,JLEV) = ZA*(ZSTATI-REAL(IINDECH,JPRB)*REAL(NGEOST_UV_FREQ,JPRB))+ZB
        PVT1(JROF,JLEV)=PVT1(JROF,JLEV)-RCORIO_FORC*(PUT0(JROF,JLEV)-ZFU(JROF,JLEV))*PDT
      ENDDO
    ENDDO

    ELSEIF (NGEOST_UV_TIME(1)/=999) THEN
    ! forcing are known at individual times
    ! time interpolation of the two forcings surrounding time t
      IINDA = 1
      IINDB = 1
    DO JT=2,NGEOST_U_NUM
!!! Compute tendency for ZSTATI (current time) in between 
!!! NGEOST_UV_TIME(JT-1) and NGEOST_UV_TIME(JT)
      IF (  NGEOST_UV_TIME(JT)>=INT(ZSTATI)) THEN
      IINDA = NGEOST_U_DEB + JT-2
      IINDB = NGEOST_U_DEB + JT-1
      ZINT=REAL(NGEOST_UV_TIME(JT),JPRB)-REAL(NGEOST_UV_TIME(JT-1),JPRB)
      DO JROF=KST,KEND
        DO JLEV=1,NFLEVG
          ZA = ( PFORC(JROF,JLEV,IINDB)-PFORC(JROF,JLEV,IINDA) ) &
           &   / ZINT
          ZB = PFORC(JROF,JLEV,IINDA)
          ZFU(JROF,JLEV) = ZA*(ZSTATI-REAL(NGEOST_UV_TIME(JT-1),JPRB))+ZB
          PVT1(JROF,JLEV)=PVT1(JROF,JLEV)-RCORIO_FORC*(PUT0(JROF,JLEV)-ZFU(JROF,JLEV))*PDT
        ENDDO
      ENDDO
      EXIT
      ENDIF
    ENDDO
!!!
    ELSE
        CALL ABOR1('Problem in the time definition of the forcing GEOST_UV')
     ENDIF

 ENDIF

  IF (NGEOST_V_NUM == 1) THEN
    ! Constant forcing
    ! Meridional componant
    IINDA = NGEOST_V_DEB
    DO JROF=KST,KEND
      DO JLEV=1,NFLEVG
        ZFV(JROF,JLEV) = PFORC(JROF,JLEV,IINDA)
        PUT1(JROF,JLEV)=PUT1(JROF,JLEV)+RCORIO_FORC*(PVT0(JROF,JLEV)-ZFV(JROF,JLEV))*PDT
      ENDDO
    ENDDO

  ELSEIF (NGEOST_V_NUM > 1) THEN

    IF (NGEOST_UV_FREQ/=999) THEN
    ! forcing are known with a constant time interval
    ! from the beginning to the end of the simulation
    ! time interpolation of the two forcings surrounding time t
    IINDA = NGEOST_V_DEB + IINDECH
    IINDB = NGEOST_V_DEB + IINDECH+1
    DO JROF=KST,KEND
      DO JLEV=1,NFLEVG
        ZA = ( PFORC(JROF,JLEV,IINDB)-PFORC(JROF,JLEV,IINDA) ) &
         &   / REAL(NGEOST_UV_FREQ,JPRB)
        ZB = PFORC(JROF,JLEV,IINDA)
        ZFV(JROF,JLEV) = ZA*(ZSTATI-REAL(IINDECH,JPRB)*REAL(NGEOST_UV_FREQ,JPRB))+ZB
        PUT1(JROF,JLEV)=PUT1(JROF,JLEV)+RCORIO_FORC*(PVT0(JROF,JLEV)-ZFV(JROF,JLEV))*PDT
      ENDDO
    ENDDO

    ELSEIF (NGEOST_UV_TIME(1)/=999) THEN
    ! forcing are known at individual times
    ! time interpolation of the two forcings surrounding time t
      IINDA = 1
      IINDB = 1
    DO JT=2,NGEOST_U_NUM
!!! Compute tendency for ZSTATI (current time) in between 
!!! NGEOST_UV_TIME(JT-1) and NGEOST_UV_TIME(JT)
      IF (  NGEOST_UV_TIME(JT)>=INT(ZSTATI)) THEN
!      PRINT*,'JT=',JT
!      PRINT*,'NGEOST_UV_TIME(JT)=',NGEOST_UV_TIME(JT)
      IINDA = NGEOST_V_DEB + JT-2
      IINDB = NGEOST_V_DEB + JT-1
      ZINT=REAL(NGEOST_UV_TIME(JT),JPRB)-REAL(NGEOST_UV_TIME(JT-1),JPRB)
      DO JROF=KST,KEND
        DO JLEV=1,NFLEVG
          ZA = ( PFORC(JROF,JLEV,IINDB)-PFORC(JROF,JLEV,IINDA) ) &
           &   / ZINT
          ZB = PFORC(JROF,JLEV,IINDA)
          ZFV(JROF,JLEV) = ZA*(ZSTATI-REAL(NGEOST_UV_TIME(JT-1),JPRB))+ZB
          PUT1(JROF,JLEV)=PUT1(JROF,JLEV)+RCORIO_FORC*(PVT0(JROF,JLEV)-ZFV(JROF,JLEV))*PDT
        ENDDO
      ENDDO
      EXIT
      ENDIF
    ENDDO
!!!
    ELSE
        CALL ABOR1('Problem in the time definition of the forcing GEOST_UV')
     ENDIF

  ENDIF
  IF (LMUSCLFA) CALL WRSCMR(86,'ZFUGEO',ZFU,NPROMA,NFLEVG)
  IF (LMUSCLFA) CALL WRSCMR(86,'ZFVGEO',ZFV,NPROMA,NFLEVG)
ENDIF

!*  Large scale advection of wind
!     ------------------------------------

IF(LUV_ADV_FRC) THEN

  IF (NU_ADV_NUM == 1) THEN
    ! constant forcing
    IINDA = NU_ADV_DEB
    DO JROF=KST,KEND
      DO JLEV=1,NFLEVG
        ZFU(JROF,JLEV) = PFORC(JROF,JLEV,IINDA)
        PUT1(JROF,JLEV)=PUT1(JROF,JLEV)+PDT*ZFU(JROF,JLEV)
      ENDDO
    ENDDO

  ELSEIF (NU_ADV_NUM > 1) THEN 

    IF (NUV_ADV_FREQ/=999) THEN
    ! forcing are known with a constant time interval
    ! from the beginning to the end of the simulation
    ! time interpolation of the two forcings surrounding time t
    IINDECH= INT(ZSTATI / NUV_ADV_FREQ)
    IINDA = NU_ADV_DEB + IINDECH
    IINDB = NU_ADV_DEB + IINDECH+1

    DO JROF=KST,KEND
      DO JLEV=1,NFLEVG
        ZA= ( PFORC(JROF,JLEV,IINDB)-PFORC(JROF,JLEV,IINDA) ) &
         &   / REAL(NUV_ADV_FREQ,JPRB)
        ZB= PFORC(JROF,JLEV,IINDA)
        ZFU(JROF,JLEV) = ZA*(ZSTATI-REAL(IINDECH,JPRB)*REAL(NUV_ADV_FREQ,JPRB))+ZB
        PUT1(JROF,JLEV)=PUT1(JROF,JLEV)+PDT*ZFU(JROF,JLEV)
      ENDDO
    ENDDO

   ELSEIF (NUV_ADV_TIME(1)/=999) THEN
    ! forcing are known at individual times
    ! time interpolation of the two forcings surrounding time t
      IINDA = 1
      IINDB = 1
    DO JT=2,NU_ADV_NUM
!!! Compute tendency for ZSTATI (current time) in between 
!!! NUV_ADV_TIME(JT-1) and NUV_ADV_TIME(JT)
      IF (  NUV_ADV_TIME(JT)>=INT(ZSTATI)) THEN
      IINDA = NU_ADV_DEB + JT-2
      IINDB = NU_ADV_DEB + JT-1
      ZINT=REAL(NUV_ADV_TIME(JT),JPRB)-REAL(NUV_ADV_TIME(JT-1),JPRB)
      DO JROF=KST,KEND
        DO JLEV=1,NFLEVG
          ZA = ( PFORC(JROF,JLEV,IINDB)-PFORC(JROF,JLEV,IINDA) ) &
           &   / ZINT
          ZB = PFORC(JROF,JLEV,IINDA)
          ZFU(JROF,JLEV) = ZA*(ZSTATI-REAL(NUV_ADV_TIME(JT-1),JPRB))+ZB
          PUT1(JROF,JLEV)=PUT1(JROF,JLEV)+PDT*ZFU(JROF,JLEV)
        ENDDO
      ENDDO
      EXIT
      ENDIF
    ENDDO
!!!
    ELSE
        CALL ABOR1('Problem in the time definition of the forcing UV_ADV')
    ENDIF 

 ENDIF

  IF (NV_ADV_NUM == 1) THEN
    ! constant forcing
    IINDA = NV_ADV_DEB
    DO JROF=KST,KEND
      DO JLEV=1,NFLEVG
        ZFV(JROF,JLEV) = PFORC(JROF,JLEV,IINDA)
        PVT1(JROF,JLEV)=PVT1(JROF,JLEV)+PDT*ZFV(JROF,JLEV)
      ENDDO
    ENDDO

  ELSEIF (NV_ADV_NUM > 1) THEN 

    IF (NUV_ADV_FREQ/=999) THEN
    ! forcing are known with a constant time interval
    ! from the beginning to the end of the simulation
    ! time interpolation of the two forcings surrounding time t
    IINDECH= INT(ZSTATI / NUV_ADV_FREQ)
    IINDA = NV_ADV_DEB + IINDECH
    IINDB = NV_ADV_DEB + IINDECH+1

    DO JROF=KST,KEND
      DO JLEV=1,NFLEVG
        ZA= ( PFORC(JROF,JLEV,IINDB)-PFORC(JROF,JLEV,IINDA) ) &
         &   / REAL(NUV_ADV_FREQ,JPRB)
        ZB= PFORC(JROF,JLEV,IINDA)
        ZFV(JROF,JLEV) = ZA*(ZSTATI-REAL(IINDECH,JPRB)*REAL(NUV_ADV_FREQ,JPRB))+ZB
        PVT1(JROF,JLEV)=PVT1(JROF,JLEV)+PDT*ZFV(JROF,JLEV)
      ENDDO
    ENDDO

    ELSEIF (NUV_ADV_TIME(1)/=999) THEN
    ! forcing are known at individual times
    ! time interpolation of the two forcings surrounding time t
      IINDA = 1
      IINDB = 1
    DO JT=2,NU_ADV_NUM
!!! Compute tendency for ZSTATI (current time) in between 
!!! NUV_ADV_TIME(JT-1) and NUV_ADV_TIME(JT)
      IF (  NUV_ADV_TIME(JT)>=INT(ZSTATI)) THEN
      IINDA = NV_ADV_DEB + JT-2
      IINDB = NV_ADV_DEB + JT-1
      ZINT=REAL(NUV_ADV_TIME(JT),JPRB)-REAL(NUV_ADV_TIME(JT-1),JPRB)
      DO JROF=KST,KEND
        DO JLEV=1,NFLEVG
          ZA = ( PFORC(JROF,JLEV,IINDB)-PFORC(JROF,JLEV,IINDA) ) &
           &   / ZINT
          ZB = PFORC(JROF,JLEV,IINDA)
          ZFV(JROF,JLEV) = ZA*(ZSTATI-REAL(NUV_ADV_TIME(JT),JPRB))+ZB
          PVT1(JROF,JLEV)=PVT1(JROF,JLEV)+PDT*ZFV(JROF,JLEV)
        ENDDO
      ENDDO
      EXIT
      ENDIF
    ENDDO
!!!
    ELSE
        CALL ABOR1('Problem in the time definition of the forcing UV_ADV')
    ENDIF 

 ENDIF
 IF (LMUSCLFA) CALL WRSCMR(86,'ZFU',ZFU,NPROMA,NFLEVG)
 IF (LMUSCLFA) CALL WRSCMR(86,'ZFV',ZFV,NPROMA,NFLEVG)
ENDIF

!*  Large scale advection of temperature
!     ------------------------------------

IF(LT_ADV_FRC) THEN

  IF (NT_ADV_NUM == 1) THEN
    ! constant forcing
    IINDA = NT_ADV_DEB
    DO JROF=KST,KEND
      DO JLEV=1,NFLEVG
        ZFT(JROF,JLEV) = PFORC(JROF,JLEV,IINDA)
        PTT1(JROF,JLEV)=PTT1(JROF,JLEV)+PDT*ZFT(JROF,JLEV)
      ENDDO
    ENDDO

  ELSEIF (NT_ADV_NUM > 1) THEN 

    IF (NT_ADV_FREQ/=999) THEN
    ! forcing are known with a constant time interval
    ! from the beginning to the end of the simulation
    ! time interpolation of the two forcings surrounding time t
    IINDECH= INT(ZSTATI / NT_ADV_FREQ)
    IINDA = NT_ADV_DEB + IINDECH
    IINDB = NT_ADV_DEB + IINDECH+1

    DO JROF=KST,KEND
      DO JLEV=1,NFLEVG
        ZA= ( PFORC(JROF,JLEV,IINDB)-PFORC(JROF,JLEV,IINDA) ) &
         &   / REAL(NT_ADV_FREQ,JPRB)
        ZB= PFORC(JROF,JLEV,IINDA)
        ZFT(JROF,JLEV) = ZA*(ZSTATI-REAL(IINDECH,JPRB)*REAL(NT_ADV_FREQ,JPRB))+ZB
        PTT1(JROF,JLEV)=PTT1(JROF,JLEV)+PDT*ZFT(JROF,JLEV)
      ENDDO
    ENDDO

    ELSEIF (NT_ADV_TIME(1)/=999) THEN
    ! forcing are known at individual times
    ! time interpolation of the two forcings surrounding time t
      IINDA = 1
      IINDB = 1
    DO JT=2,NT_ADV_NUM
!!! Compute tendency for ZSTATI (current time) in between 
!!! NT_ADV_TIME(JT-1) and NT_ADV_TIME(JT)
!      PRINT*,'JT=',JT
!      PRINT*,'NT_ADV_TIME(JT)=',NT_ADV_TIME(JT)
!      PRINT*,'ZSTATI=',ZSTATI
      IF (  NT_ADV_TIME(JT)>INT(ZSTATI)) THEN
      IINDA = NT_ADV_DEB + JT-2
      IINDB = NT_ADV_DEB + JT-1
!      PRINT*,'IINDA=',IINDA 
!      PRINT*,'IINDB=',IINDB
      ZINT=REAL(NT_ADV_TIME(JT),JPRB)-REAL(NT_ADV_TIME(JT-1),JPRB)
      DO JROF=KST,KEND
        DO JLEV=1,NFLEVG
          ZA = ( PFORC(JROF,JLEV,IINDB)-PFORC(JROF,JLEV,IINDA) ) &
           &   / ZINT
          ZB = PFORC(JROF,JLEV,IINDA)
          ZFT(JROF,JLEV) = ZA*(ZSTATI-REAL(NT_ADV_TIME(JT-1),JPRB))+ZB
          PTT1(JROF,JLEV)=PTT1(JROF,JLEV)+PDT*ZFT(JROF,JLEV)
        ENDDO
      ENDDO
      EXIT
      ENDIF
    ENDDO
!!!
    ELSE
        CALL ABOR1('Problem in the time definition of the forcing T_ADV')
    ENDIF 
 ENDIF
 IF (LMUSCLFA) CALL WRSCMR(86,'ZFT',ZFT,NPROMA,NFLEVG)
ENDIF

!*  Large scale advection of specific humidity
!     ------------------------------------------

IF(LQV_ADV_FRC) THEN

  IF (NQV_ADV_NUM == 1) THEN
    ! Constant forcing
    IINDA = NQV_ADV_DEB
    DO JROF=KST,KEND
      DO JLEV=1,NFLEVG
        ZFQ(JROF,JLEV) = PFORC(JROF,JLEV,IINDA)
        PQT1(JROF,JLEV)=PQT1(JROF,JLEV)+PDT*ZFQ(JROF,JLEV)
      ENDDO
    ENDDO

  ELSEIF (NQV_ADV_NUM > 1) THEN

    IF (NQV_ADV_FREQ/=999) THEN
    ! forcing are known with a constant time interval
    ! from the beginning to the end of the simulation
    ! time interpolation of the two forcings surrounding time t
    IINDECH= INT(ZSTATI / NQV_ADV_FREQ)
    IINDA = NQV_ADV_DEB + IINDECH
    IINDB = NQV_ADV_DEB + IINDECH+1

    DO JROF=KST,KEND
      DO JLEV=1,NFLEVG
        ZA= ( PFORC(JROF,JLEV,IINDB)-PFORC(JROF,JLEV,IINDA) ) &
         &   / REAL(NQV_ADV_FREQ,JPRB)
        ZB= PFORC(JROF,JLEV,IINDA)
        ZFQ(JROF,JLEV) = ZA*(ZSTATI-REAL(IINDECH,JPRB)*REAL(NQV_ADV_FREQ,JPRB))+ZB
        PQT1(JROF,JLEV)=PQT1(JROF,JLEV)+PDT*ZFQ(JROF,JLEV)
      ENDDO
    ENDDO

    ELSEIF (NQV_ADV_TIME(1)/=999) THEN
    ! forcing are known at individual times
    ! time interpolation of the two forcings surrounding time t
      IINDA = 1
      IINDB = 1
    DO JT=2,NQV_ADV_NUM
!!! Compute tendency for ZSTATI (current time) in between 
!!! NQV_ADV_TIME(JT-1) and NQV_ADV_TIME(JT)
!      PRINT*,'JT=',JT
!      PRINT*,'NQV_ADV_TIME(JT)=',NQV_ADV_TIME(JT)
!      PRINT*,'ZSTATI=',ZSTATI
      IF (  NQV_ADV_TIME(JT)>=INT(ZSTATI)) THEN
      IINDA = NQV_ADV_DEB + JT-2
      IINDB = NQV_ADV_DEB + JT-1
!      PRINT*,'IINDA=',IINDA 
!      PRINT*,'IINDB=',IINDB
      ZINT=REAL(NQV_ADV_TIME(JT),JPRB)-REAL(NQV_ADV_TIME(JT-1),JPRB)
      DO JROF=KST,KEND
        DO JLEV=1,NFLEVG
          ZA = ( PFORC(JROF,JLEV,IINDB)-PFORC(JROF,JLEV,IINDA) ) &
           &   / ZINT
          ZB = PFORC(JROF,JLEV,IINDA)
          ZFQ(JROF,JLEV) = ZA*(ZSTATI-REAL(NQV_ADV_TIME(JT-1),JPRB))+ZB
          PQT1(JROF,JLEV)=PQT1(JROF,JLEV)+PDT*ZFQ(JROF,JLEV)
        ENDDO
      ENDDO
      EXIT
      ENDIF
    ENDDO
!!!
    ELSE
        CALL ABOR1('Problem in the time definition of the forcing QV_ADV')
     ENDIF

  ENDIF

  IF (LMUSCLFA) CALL WRSCMR(86,'ZFQ',ZFQ,NPROMA,NFLEVG)
ENDIF

! NUDGING PART !
IF(LT_NUDG) THEN
    DO JROF=KST,KEND
      DO JLEV=1,NTRELAXT
        PTT1(JROF,JLEV)=PTT1(JROF,JLEV)+(PFORC(JROF,JLEV,NT_NUDG)-PTT0(JROF,JLEV)) &
             & *PDT/RELAX_TAUT
      ENDDO
    ENDDO
ENDIF
IF(LQV_NUDG) THEN
    DO JROF=KST,KEND
      DO JLEV=1,NTRELAXQ
        PQT1(JROF,JLEV)=PQT1(JROF,JLEV)+(PFORC(JROF,JLEV,NQV_NUDG)-PQT0(JROF,JLEV)) &
             & *PDT/RELAX_TAUQ
      ENDDO
    ENDDO
ENDIF
IF(LUV_NUDG) THEN
    IF (NU_NUDG > 0 ) THEN
      DO JROF=KST,KEND
      DO JLEV=1,NTRELAXU
        PUT1(JROF,JLEV)=PUT1(JROF,JLEV)+(PFORC(JROF,JLEV,NU_NUDG)-PUT0(JROF,JLEV)) &
             & *PDT/RELAX_TAUU
      ENDDO
      ENDDO
    ENDIF
    IF (NV_NUDG > 0 ) THEN
      DO JROF=KST,KEND
      DO JLEV=1,NTRELAXU
        PVT1(JROF,JLEV)=PVT1(JROF,JLEV)+(PFORC(JROF,JLEV,NV_NUDG)-PVT0(JROF,JLEV)) &
             & *PDT/RELAX_TAUU
      ENDDO
      ENDDO
    ENDIF
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CP_FORCING',1,ZHOOK_HANDLE)
END SUBROUTINE CP_FORCING
