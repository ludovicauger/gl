SUBROUTINE FPOLIS(KFLD,KADFLD,KAFPB,KST,KEND,PROW,PNW,PSW,PBUF,&
 & KL0,KFLDMAX,KFPROMA,KFLDBUF,KPKTBUF)  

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
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------
#endif

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KAFPB 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDMAX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDBUF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPKTBUF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLD 
INTEGER(KIND=JPIM),INTENT(IN)    :: KADFLD 
INTEGER(KIND=JPIM),INTENT(IN)    :: KST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PROW(KFPROMA,KFLDMAX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PNW(KFPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSW(KFPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PBUF(KAFPB*KFLDBUF*KPKTBUF) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KL0(KFPROMA,0:2) 
INTEGER(KIND=JPIM) :: JFP

REAL(KIND=JPRB) :: Z0, ZVAL0, ZVALE, ZVALN, ZVALNE, ZVALNW,&
 & ZVALS, ZVALSE, ZVALSW, ZVALW, ZVALX  
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

!*       1. ALTERATION 
!           ----------

IF (LHOOK) CALL DR_HOOK('FPOLIS',0,ZHOOK_HANDLE)
DO JFP=KST,KEND

  ZVAL0 =PBUF(KADFLD+KL0(JFP,1)+1)
  ZVALE =PBUF(KADFLD+KL0(JFP,1)+2)
  ZVALSW=PBUF(KADFLD+KL0(JFP,2)+1)
  ZVALSE=PBUF(KADFLD+KL0(JFP,2)+2)
  ZVALNW=PBUF(KADFLD+KL0(JFP,0)+1)
  ZVALNE=PBUF(KADFLD+KL0(JFP,0)+2)
  ZVALW =PBUF(KADFLD+KL0(JFP,1)  )

  ZVALS=(1.0_JPRB-PSW(JFP))*ZVALSE + PSW(JFP)*ZVALSW
  ZVALN=(1.0_JPRB-PNW(JFP))*ZVALNE + PNW(JFP)*ZVALNW

  ZVALX=MAX(ZVALN,ZVALS,ZVALW,ZVALE)

  Z0=MAX(0.0_JPRB,-SIGN(1.0_JPRB,-ZVAL0))
  PROW(JFP,KFLD) = Z0*ZVAL0 -(1.0_JPRB-Z0)*ZVALX

ENDDO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('FPOLIS',1,ZHOOK_HANDLE)
END SUBROUTINE FPOLIS
