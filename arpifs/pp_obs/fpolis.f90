SUBROUTINE FPOLIS(KFLD,KADFLD,KAFPB,KST,KEND,PROW,PNW,PSW,PBUF,&
                  &KL0,KFLDMAX,KFPROMA,KFLDBUF,KPKTBUF)

#ifdef DOC

!**** *FPOLIS*  - FULL-POS alteration of input precipitations fields

!     PURPOSE.
!     --------
!        The field to modify is assumed to be positive or zero.
!        To avoid enlargement of the precipitation areas, input fields are 
!        transformed so that there are negative values at the points with
!        no precipitations. Output fields should then be filtered after 
!        horizontal interpolations.
!        This negative value is computed as the opposite of the maximum
!        value of the nearest points : 4 points if the grid is regular 
!        (NW, SW, E, W) ; 4 to 6 points is the grid is reduced 
!        (NW, NE, SW, SE, E, W).              
!        Location of the points:

!                         NW     NE      

!                      W     0       E      

!                         SW     SE     

!        Actually, NW and NE points on one side, and  SW and SE points on
!        the other side are replaced by a linear interpolations of (NW,NE) 
!        and (SW,SE) points.

!**   INTERFACE.
!     ----------
!       *CALL* *FPOLIS*

!        EXPLICIT ARGUMENTS
!        --------------------
!        INPUT:
!         KFLD   : field index in output row.
!         KADFLD : field index in input buffer.
!         KAFPB  : horizontal dimension of a field in the buffer.
!         KST    : first output point in row.
!         KEND   : last output point in row.
!         PNW    : weight of NW point
!         PSW    : weight of SW point
!         PBUF   : buffer which contain the fields to modify.
!         KL0    : index of the three western points (NW=0,W=1,SW=2)
!         KFLDMAX: maximum number of fields in row.
!         KFPROMA: length of the output row.
!         KFLDBUF: number of fields in buffer.
!         KPKTBUF: number of packets in buffer

!        OUTPUT:
!         PROW   : modified field.

!        IMPLICIT ARGUMENTS
!        --------------------
!          None

!     METHOD.
!     -------

!     EXTERNALS.
!     ----------
!      None.

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        See documentation about FULL-POS.

!     AUTHOR.
!     -------
!        K. YESSAD (APRIL 1997) after routines FPMODPREC and FPHOR12 of 
!         R. EL KHATIB and some interpolations routines.

!     MODIFICATIONS.
!     --------------
!        98-02-06 R. El Khatib : slightly rewritten
!     ------------------------------------------------------------------
#endif


#include "tsmbkind.h"

IMPLICIT NONE


INTEGER_M,INTENT(IN)  :: KFLD,KADFLD,KAFPB,KST,KEND
INTEGER_M,INTENT(IN)  :: KFLDMAX,KFPROMA,KFLDBUF,KPKTBUF
INTEGER_M,INTENT(IN)  :: KL0(KFPROMA,0:2)
REAL_B,   INTENT(IN)  :: PNW(KFPROMA), PSW(KFPROMA)
REAL_B,   INTENT(IN)  :: PBUF(KAFPB*KFLDBUF*KPKTBUF)

REAL_B,   INTENT(OUT) :: PROW(KFPROMA,KFLDMAX)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JFP

!     LOCAL REAL SCALARS
REAL_B :: Z0, ZVAL0, ZVALE, ZVALN, ZVALNE, ZVALNW,&
          &ZVALS, ZVALSE, ZVALSW, ZVALW, ZVALX


!     ------------------------------------------------------------------

!*       1. ALTERATION 
!           ----------

DO JFP=KST,KEND

  ZVAL0 =PBUF(KADFLD+KL0(JFP,1)+1)
  ZVALE =PBUF(KADFLD+KL0(JFP,1)+2)
  ZVALSW=PBUF(KADFLD+KL0(JFP,2)+1)
  ZVALSE=PBUF(KADFLD+KL0(JFP,2)+2)
  ZVALNW=PBUF(KADFLD+KL0(JFP,0)+1)
  ZVALNE=PBUF(KADFLD+KL0(JFP,0)+2)
  ZVALW =PBUF(KADFLD+KL0(JFP,1)  )

  ZVALS=(_ONE_-PSW(JFP))*ZVALSE + PSW(JFP)*ZVALSW
  ZVALN=(_ONE_-PNW(JFP))*ZVALNE + PNW(JFP)*ZVALNW

  ZVALX=MAX(ZVALN,ZVALS,ZVALW,ZVALE)

  Z0=MAX(_ZERO_,-SIGN(_ONE_,-ZVAL0))
  PROW(JFP,KFLD) = Z0*ZVAL0 -(_ONE_-Z0)*ZVALX

ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE FPOLIS
