SUBROUTINE MYGPRH

!**** *GPRH* - COMPUTES ES AND RH FROM T AND Q

!     PURPOSE.  COMPUTES SATURATION VAPOUR PRESSURE AND RELATIVE
!     --------  HUMIDITY FROM TEMPERATURE AND SPECIFIC HUMIDITY.

!**   INTERFACE.
!     ----------
!        *CALL* *GPRH(..)*

!        EXPLICIT ARGUMENTS
!        --------------------
!        LECMWF               - ECMWF PHYSICS
!        LDWMORH              - WMO CONSIDER WATER PHASE ONLY          (INPUT)
!        LNEIGE               - KEY FOR THE CRYOSCOPIC CYCLE (PHYSICS AND THERMODS.). (ARP PHYSICS) 
!        PRHMAX               - MAXIMUM RELATIVE HUMIDITY              (INPUT)
!        PRHMIN               - MINIMUM RELATIVE HUMIDITY              (INPUT)

!        IMPLICIT ARGUMENTS :   PHYSICAL CONSTANTS FROM COMMONS YOMCST
!        --------------------   AND YOMPHY, FUNCTIONS FROM FCTTRM.

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.     NONE.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        MATS HAMRUD AND PHILIPPE COURTIER  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 88-02-04
!     Per Unden : 1997-04-29  Use Tetens formula with new coefficients
!     E. Andersson  99-08-17  and Pedro, WMO consider water phase only.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE mod_flds , ONLY : PQF5, PTF5, PPRESF5, PRH, &
                       & LECMWF, LDWMORH, LNEIGE, PRHMAX, PRHMIN 

USE mod_kons,  ONLY : jpim, jprb, missing, RV       ,RCPV     ,RETV     ,RCW      ,&
 & RCS      ,RLVTT    ,RLSTT    ,RTT      ,RALPW    ,&
 & RBETW    ,RGAMW    ,RALPS    ,RBETS    ,RGAMS    ,&
 & RALPD    ,RBETD    ,RGAMD ,& 
 & R2ES     ,R3LES    ,R3IES    ,R4LES    ,&
 & R4IES    ,R5LES    ,R5IES    ,R5ALVCP ,R5ALSCP  ,&
 & RALVDCP  ,RALSDCP  ,RTWAT    ,RTICE   ,RTICECU,&
 & RTWAT_RTICE_R      ,RTWAT_RTICECU_R  

!     ------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB) :: ZDELTA, PES, ZRH

LOGICAL, PARAMETER :: LDYNCORE=.FALSE., LAQUA=.FALSE.

INTEGER(KIND=JPIM) :: i,j,k, dimx, dimy, dimz

!     ------------------------------------------------------------------

#include "fcttre.h"
#include "fcttrm.h"

!     ------------------------------------------------------------------

        dimx=size(PQF5,1)
        dimy=size(PQF5,2)
        dimz=size(PQF5,3)

    do i=1,dimx
      do j=1,dimy
        do k=1,dimz

    if ( PTF5(i,j,k) == missing .or. PPRESF5(i,j,k) == missing .or. &
       & PQF5(i,j,k) == missing ) cycle

       IF(LECMWF) THEN

         IF(LDWMORH) THEN
         PES=(RETV+1.0_JPRB)*FOEEWMO(PTF5(i,j,k))

         ELSE

         PES=(RETV+1.0_JPRB)*FOEEWM(PTF5(i,j,k))
         ENDIF
      
       ELSE

         IF(LNEIGE) THEN
         ZDELTA=MAX(0.0_JPRB,SIGN(1.0_JPRB,RTT-PTF5(i,j,k)))
         PES=FOEW(PTF5(i,j,k),ZDELTA)

         ELSE

         ZDELTA=0.0_JPRB
         PES=FOEW(PTF5(i,j,k),ZDELTA)
         ENDIF

       ENDIF

        ZRH=(PPRESF5(i,j,k)*PQF5(i,j,k)*(RETV+1.0_JPRB))&
       & /((1.0_JPRB+RETV*PQF5(i,j,k))*PES)

        PRH(i,j,k)=MAX(PRHMIN,MIN(ZRH,PRHMAX) )
        
       enddo
      enddo
    enddo 

END SUBROUTINE MYGPRH
