SUBROUTINE ESRLX (KPROMA,KSTART,KPROF,KFLEV,KGALEF &
 &,PALFA &
 &,PUT3,PVT3,PTT3,PQT3,PO3T3,PLT3,PIT3,PSPD3,PSVD3,PSVT3,PSPT3 &
 &,PUT0,PVT0,PTT0,PQT0,PO3T0,PLT0,PIT0,PSPD0,PSVD0,PSVT0,PSPT0)

!**** *ESRLX* - Coupling of variables

!     Purpose : Add the contribution of large-scale fields
!     -------   to obtain final value of state 0 variable.

!               This operation is equivalent to a doubly-periodici-
!               sation

!** Interface :
!   ----------
!              *CALL* *ESRLX(....)
!              Explicit arguments :
!              -------------------
!              KPROMA : first dimension of arrays (horizontal)
!              KFLEV  : number of levels
!              KSART  : beginning of loops
!              KPROF  : end of loop
!              KGALEF : number of effective alpha functions

!              PALFA  : alpha functions

!              PUT3      : zonal wind large scale
!              PVT3      : meridional wind large scale
!              PTT3      : temperature large scale
!              PQT3      : humidity large scale
!              PO3T3     : thermodynamical ozone large scale
!              PLT3      : liquid water large scale
!              PIT3      : ice          large scale
!              PSPD3     : pressure deparure   (nh dyn) large scale
!              PSVD3     : vertical divergence (nh dyn) large scale
!              PSVT3     : passiv scalars large scale
!              PSPT3     : surface pressure variable large scale

!              PUT0      : zonal wind time t
!              PVT0      : meridional wind time t
!              PTT0      : temperature time t
!              PQT0      : humidity time t
!              PO3T0     : thermodynamical ozone time t
!              PLT0      : liquid water time t
!              PIT0      : ice          time t
!              PSPD0     : pressure deparure   (nh dyn) time t
!              PSVD0     : vertical divergence (nh dyn) time t
!              PSVT0     : passiv scalars time t
!              PSPT0     : surface pressure variable time t

!          Implicit arguments :  Dimensions, logical for derivatives
!          -------------------   indirect addressing array for alpha
!     Method.
!     ------
!     Externals.
!     ---------
!            none
!     Reference.
!     ---------
!     Documentation of ARPEGE/ALADIN
!     Author.
!     ------
!        A. Joly CNRM/GMAP

!     Modifications.
!     -------------
!        Original : 5/10/92
!        09/02/95 : R. Bubnova: new variables and suppressing derivatives
!        Modified : 95-06-04  F90-LD
!        Modified : 96-06-12  L.D. ->AL06
!        Modified : 01-03-16  M. Szczech thermodynamical ozone
!------------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : LNHDYN
USE YOMDIM   , ONLY : NFPASS   ,LSPL     ,LSPI     ,LSPO3
USE YEMBICU  , ONLY : NFALFA


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFLEV
INTEGER_M :: KGALEF
INTEGER_M :: KPROF
INTEGER_M :: KPROMA
INTEGER_M :: KSTART




REAL_B :: PALFA (KPROMA,KGALEF)

REAL_B :: PUT3(KPROMA,KFLEV)
REAL_B :: PVT3(KPROMA,KFLEV)
REAL_B :: PTT3(KPROMA,KFLEV)
REAL_B :: PQT3(KPROMA,KFLEV)
REAL_B :: PO3T3(KPROMA,KFLEV)
REAL_B :: PLT3(KPROMA,KFLEV)
REAL_B :: PIT3(KPROMA,KFLEV)
REAL_B :: PSPD3(KPROMA,KFLEV)
REAL_B :: PSVD3(KPROMA,KFLEV)
REAL_B :: PSVT3(KPROMA,KFLEV,NFPASS)
REAL_B :: PSPT3(KPROMA)

REAL_B :: PUT0(KPROMA,KFLEV)
REAL_B :: PVT0(KPROMA,KFLEV)
REAL_B :: PTT0(KPROMA,KFLEV)
REAL_B :: PQT0(KPROMA,KFLEV)
REAL_B :: PO3T0(KPROMA,KFLEV)
REAL_B :: PLT0(KPROMA,KFLEV)
REAL_B :: PIT0(KPROMA,KFLEV)
REAL_B :: PSPD0(KPROMA,KFLEV)
REAL_B :: PSVD0(KPROMA,KFLEV)
REAL_B :: PSVT0(KPROMA,KFLEV,NFPASS)
REAL_B :: PSPT0(KPROMA)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IALFI, IALFL, IALFP, IALFQ, IALFO3, IALFS, IALFT,&
             &IALFU, IALPD, IALVD, JFLD, JLEV, JROF


!*     MISCELANEOUS INITIALIZATION

!     POINTERS IN ALPHA FUNCTIONS ARRAYS

IALFU = MIN(NFALFA(1),KGALEF)
IALFT = MIN(NFALFA(2),KGALEF)
IALFQ = MIN(NFALFA(3),KGALEF)
IALFP = MIN(NFALFA(4),KGALEF)
IF (LNHDYN) THEN
  IALPD = MIN(NFALFA(5),KGALEF)
  IALVD = MIN(NFALFA(6),KGALEF)
ENDIF
IF (LSPO3) THEN
  IALFO3 = IALFQ
ENDIF
IF (LSPL) THEN
  IALFL = IALFQ
ENDIF
IF (LSPI) THEN
  IALFI = IALFQ
ENDIF
IALFS = IALFQ

!*
!--------------------------------------------------------------------
!     1.- MAIN VARIABLES


DO JLEV = 1, KFLEV
  DO JROF = KSTART, KPROF
! U-component
    PUT0(JROF,JLEV) = PUT0(JROF,JLEV) + PALFA(JROF,IALFU)*&
     &( PUT3(JROF,JLEV) - PUT0(JROF,JLEV) )
! V-component
    PVT0(JROF,JLEV) = PVT0(JROF,JLEV) + PALFA(JROF,IALFU)*&
     &( PVT3(JROF,JLEV) - PVT0(JROF,JLEV) )
! Temperature
    PTT0(JROF,JLEV) = PTT0(JROF,JLEV) + PALFA(JROF,IALFT)*&
     &( PTT3(JROF,JLEV) - PTT0(JROF,JLEV) )
! Q: specific humidity
    PQT0(JROF,JLEV) = PQT0(JROF,JLEV) + PALFA(JROF,IALFQ)*&
     &( PQT3(JROF,JLEV) - PQT0(JROF,JLEV) )

  ENDDO
ENDDO

! Surface pressure

DO JROF = KSTART, KPROF
  PSPT0(JROF) = PSPT0(JROF) + PALFA(JROF,IALFP)*( PSPT3(JROF) - PSPT0(JROF) )
ENDDO

!--------------------------------------------------------------------
!*    2.- NON HYDROSTATIC VARIABLES


IF (LNHDYN) THEN

  DO JLEV = 1, KFLEV
    DO JROF = KSTART, KPROF
! Pressure departure
      PSPD0(JROF,JLEV) = PSPD0(JROF,JLEV) + PALFA(JROF,IALPD)*&
       &( PSPD3(JROF,JLEV) - PSPD0(JROF,JLEV) )
! Vertical divergence
      PSVD0(JROF,JLEV) = PSVD0(JROF,JLEV) + PALFA(JROF,IALVD)*&
       &( PSVD3(JROF,JLEV) - PSVD0(JROF,JLEV) )
    ENDDO
  ENDDO

ENDIF

!--------------------------------------------------------------------
!*    3.- OZONE 


IF (LSPO3) THEN

  DO JLEV = 1, KFLEV
    DO JROF = KSTART, KPROF
      PO3T0(JROF,JLEV) = PO3T0(JROF,JLEV) + PALFA(JROF,IALFO3)*&
       &( PO3T3(JROF,JLEV) - PO3T0 (JROF,JLEV) )
    ENDDO
  ENDDO

ENDIF

!--------------------------------------------------------------------
!*    4.- LIQUID WATER


IF (LSPL) THEN

  DO JLEV = 1, KFLEV
    DO JROF = KSTART, KPROF
      PLT0(JROF,JLEV) = PLT0(JROF,JLEV) + PALFA(JROF,IALFL)*&
       &( PLT3(JROF,JLEV) - PLT0 (JROF,JLEV) )
    ENDDO
  ENDDO

ENDIF

!--------------------------------------------------------------------
!*    5.- ICE


IF (LSPI) THEN

  DO JLEV = 1, KFLEV
    DO JROF = KSTART, KPROF
      PIT0(JROF,JLEV) = PIT0(JROF,JLEV) + PALFA(JROF,IALFI)*&
       &( PIT3(JROF,JLEV) - PIT0 (JROF,JLEV) )
    ENDDO
  ENDDO

ENDIF

!--------------------------------------------------------------------
!*    6.- PASSIVE SCALARS



DO JFLD = 1, NFPASS
  DO JLEV = 1, KFLEV
    DO JROF = KSTART, KPROF
      PSVT0(JROF,JLEV,JFLD) = PSVT0(JROF,JLEV,JFLD) +&
       &PALFA(JROF,IALFS)*( PSVT3(JROF,JLEV,JFLD)-&
       &PSVT0(JROF,JLEV,JFLD) )
    ENDDO
  ENDDO
ENDDO

RETURN
END SUBROUTINE ESRLX
