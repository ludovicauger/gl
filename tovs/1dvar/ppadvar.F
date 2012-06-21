       SUBROUTINE PPADVAR(PROF,TVBAR,THICK,PWC,TVBST)

! ROUTINE.
! --------
!    PPADVAR

! PURPOSE.
! --------
!     ROUTINE CALLED AFTER ADVAR TO POST-PROCESS 1DVAR RETRIEVED LEVEL
!     PRODUCT TO MEAN LAYER VIRTUAL TEMPERATURES AND PRECIPITABLE
!     WATER VALUES (EQUIVALENT TO NESDIS RETRIEVED LAYER PRODUCTS)
!     ** Note the units of PWC are Kg/m2 (in PRESAT they are m)

! INTERFACE.
! ----------
!     CALL PPADVAR(PROF,TVBAR,THICK,PWC,TVBST) 

! INPUT.
! ------
!    PROF  - input profile vector

! OUTPUT.
! -------
!   TVBAR  - vector of mean layer virtual temperatures         
!   THICK  - vector of NESDIS layer thicknesses                
!   PWC    - vector of mean layer precipitable water values
!   TVBST  - vector of special mean layer virtual temperatures (for stab check)         

! EXTERNALS.
! ----------
!       NONE

! AUTHOR.
! -------
! Tony McNally (Jan 96)
! Converted to F90 Brett Harris (Jun 97)

#include "param_1dvar.h"

!  Dummy Variables

      REAL, INTENT(IN)  :: PROF(JPTLNPF)
      REAL, INTENT(OUT) :: TVBAR(JPTNLAY), THICK(JPTNLAY)
      REAL, INTENT(OUT) :: PWC(JPTNPWC), TVBST(3)

!  Common Blocks

#include "cplevs.h"

!  Local Variables

      REAL :: TV(JPRTLEV), HUM(JPRTLEV)

      INTEGER :: NLEV(JPTNLAY) = (/4,3,5,4,3,3,5,3,3,2,5,3,4,3,2/)
      INTEGER :: NLEVSTAB(3)   = (/6,5,6/)

      INTEGER :: IST, ILAY, I, LST
      REAL    :: SUMTV, SUMDP, SUMPW1, SUMPW2, SUMPW3

! Start of Routine
! ----------------

!  Convert Humidity to kg/kg

      HUM(JPRTLEV-JPHUMLV+1:JPRTLEV) = 
     $           EXP(PROF(JPRTLEV+1:JPRTLEV+JPHUMLV))/1000.0
      HUM(1:JPRTLEV-JPHUMLV) = 0.0

!  Convert all temperatures to virtual temperatures

      TV(1:JPRTLEV) = MAX(0.0,PROF(1:JPRTLEV)/(1.0-0.6*HUM(1:JPRTLEV)))

!  Construct averages for NESDIS thick layers

      IST = JPRTLEV

      DO ILAY=1, 15

        LST = IST - NLEV(ILAY) + 1

        SUMTV = 0.5*SUM((TV(LST+1:IST)+TV(LST:IST-1))*DLP(LST:IST-1))
        SUMDP = SUM(DLP(LST:IST-1))
        TVBAR(ILAY) = SUMTV/SUMDP

        THICK(ILAY) = Kth*TVBAR(ILAY)*(LOG(PLEVS(IST))-LOG(PLEVS(LST)))

        IST = LST

      ENDDO

!  Special summing for stability departures

      IST = JPRTLEV
      DO ILAY=1, 3 
        LST = IST - NLEVSTAB(ILAY) + 1
        SUMTV = 0.5*SUM((TV(LST+1:IST)+TV(LST:IST-1))*DLP(LST:IST-1))
        SUMDP = SUM(DLP(LST:IST-1))
        TVBST(ILAY) = SUMTV/SUMDP
        IST = LST
      ENDDO

!  Sum up Humidity for PWC values

      PWC(1) = Kpc*0.5*SUM((HUM(36:40)+HUM(35:39))*DP(35:39)) ! (1000-700mb)
      PWC(2) = Kpc*0.5*SUM((HUM(32:35)+HUM(31:34))*DP(31:34)) ! (700-500mb)
      PWC(3) = Kpc*0.5*SUM((HUM(27:31)+HUM(26:30))*DP(26:30)) ! (500-300mb)

! End of Routine
! --------------

      RETURN
      END SUBROUTINE PPADVAR
