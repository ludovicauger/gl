      SUBROUTINE ESTRCP(KLAT1,KLAT2,KSTART,KPROF,
     &                  PSPD0,PSVD0,PSPD0L,PSPD0M,PSVD0L,
     &                  PE3Y ,PERR ,PEGHL ,PEGHM ,PEWW)


      USE YOMDIM   , ONLY : NFLEVG   ,NPROMA
      USE YOMSC2   , ONLY : NDIST    ,NDIEND
      USE YOMCT0   , ONLY : LMESSP

#ifdef DOC
!**** *ESTRCP* - Copy of "strangers" in non hydrostatic

!     Purpose.
!     --------
!           Strangers are copied to the 'GPNH' tables.

!**   Interface.
!     ----------
!        *CALL* *ESTRCP(...)*

!        Explicit arguments :
!        --------------------
!        KLAT1     : first latitude of the packet
!        KLAT2     : last  latitude of the packet
!        KSTART    : first work element in message passing case
!        KPROF     : last  work element in message passing case
!        PSPD0     : contains "Y" (combined 2*Y(0) - Y(9))
!        PSVD0     : contains "reduced" gas constant time t
!        PSPD0L    : contains half-level x- geopotential gradient time t
!        PSPD0M    : contains half-level y- geopotential gradient time t
!        PSVD0L    : contains weights to calcul half-level winds.
!        PE3Y      :  "Y" (combined 2*Y(0) - Y(9))
!        PERR      :  "reduced" gas constant time t
!        PEGHL     :   half-level x- geopotential gradient time t
!        PEGHM     :   half-level y- geopotential gradient time t
!        PEWW      :   weights to calcul half-level winds.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ALADIN documentation on non hydrostatic

!     Author.
!     -------
!        Radmila Bubnova    *CNRM/GMAP - stage *

!     Modifications.
!     --------------
!      Original : 95-02-23
!      Checked  : 95-06-07  F90-LD
!      Modified : 97-05-23  by Radmila: adapting to the message passing
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)


      REAL PSPD0 (NPROMA,NFLEVG)
      REAL PSVD0 (NPROMA,NFLEVG)
      REAL PSPD0L(NPROMA,NFLEVG)
      REAL PSPD0M(NPROMA,NFLEVG)
      REAL PSVD0L(NPROMA,NFLEVG)

      REAL PE3Y  (NPROMA,NFLEVG)
      REAL PERR  (NPROMA,NFLEVG)
      REAL PEGHL (NPROMA,NFLEVG)
      REAL PEGHM (NPROMA,NFLEVG)
      REAL PEWW  (NPROMA,NFLEVG)


!     ------------------------------------------------------------------

!*       1.    Copy to GPNH tables.
!              --------------------


      IF(LMESSP) THEN
        IST  =KSTART       
        IEND =KPROF           
      ELSE           
        IST  =NDIST (KLAT1)
        IEND =NDIEND(KLAT2)
      ENDIF          

      DO JLEV=1, NFLEVG
        DO JROF=IST,IEND
          PE3Y  (JROF,JLEV) = PSPD0 (JROF,JLEV  )
          PERR  (JROF,JLEV) = PSVD0 (JROF,JLEV  )
          PEGHL (JROF,JLEV) = PSPD0L(JROF,JLEV  )
          PEGHM (JROF,JLEV) = PSPD0M(JROF,JLEV  )
          PEWW  (JROF,JLEV) = PSVD0L(JROF,JLEV  )
        ENDDO   
      ENDDO   

      RETURN
      END SUBROUTINE ESTRCP
