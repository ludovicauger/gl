      SUBROUTINE ESTRCPAD(KLAT1,KLAT2,KSTART,KPROF ,
     &                    PSPD0,PSVD0,PSPD0L,PSPD0M,PSVD0L,
     &                    PSPD5,PSVD5,PSPD5L,PSPD5M,PSVD5L,
     &                    PE3Y ,PERR ,PEGHL ,PEGHM ,PEWW  ,
     &                    PE3Y5,PERR5,PEGHL5,PEGHM5,PEWW5  )


      USE YOMDIM   , ONLY : NFLEVG   ,NPROMA
      USE YOMSC2   , ONLY : NDIST    ,NDIEND
      USE YOMCT0   , ONLY : LMESSP

#ifdef DOC
!**** *ESTRCPAD* - Copy of "strangers" in non hydrostatic for adjoint

!     Purpose.
!     --------
!           Strangers are copied to the 'GPNH' tables and 'GPNH5'.

!**   Interface.
!     ----------
!        *CALL* *ESTRCPAD(...)*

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
!  trajectory
!        PSPD5     : contains "Y" (combined 2*Y(0) - Y(9))
!        PSVD5     : contains "reduced" gas constant time t
!        PSPD5L    : contains half-level x- geopotential gradient time t
!        PSPD5M    : contains half-level y- geopotential gradient time t
!        PSVD0L    : contains weights to calcul half-level winds.
!        PE3Y5     :  "Y" (combined 2*Y(0) - Y(9))
!        PERR5     :  "reduced" gas constant time t
!        PEGHL5    :   half-level x- geopotential gradient time t
!        PEGHM5    :   half-level y- geopotential gradient time t
!        PEWW5     :   weights to calcul half-level winds.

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
!        Martin Charron    *CNRM/GMAP - visiteur *

!     Modifications.
!     --------------
!      Original : November 1998
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)


      REAL PSPD0 (NPROMA,NFLEVG) , PSPD5 (NPROMA,NFLEVG)
      REAL PSVD0 (NPROMA,NFLEVG) , PSVD5 (NPROMA,NFLEVG)
      REAL PSPD0L(NPROMA,NFLEVG) , PSPD5L(NPROMA,NFLEVG)
      REAL PSPD0M(NPROMA,NFLEVG) , PSPD5M(NPROMA,NFLEVG)
      REAL PSVD0L(NPROMA,NFLEVG) , PSVD5L(NPROMA,NFLEVG)

      REAL PE3Y  (NPROMA,NFLEVG) , PE3Y5  (NPROMA,NFLEVG)
      REAL PERR  (NPROMA,NFLEVG) , PERR5  (NPROMA,NFLEVG)
      REAL PEGHL (NPROMA,NFLEVG) , PEGHL5 (NPROMA,NFLEVG)
      REAL PEGHM (NPROMA,NFLEVG) , PEGHM5 (NPROMA,NFLEVG)
      REAL PEWW  (NPROMA,NFLEVG) , PEWW5  (NPROMA,NFLEVG)


!     ------------------------------------------------------------------

!*       1.    Copy to GPNH and GPNH5 tables.
!              ------------------------------


      IF(LMESSP) THEN
        IST  =KSTART       
        IEND =KPROF           
      ELSE           
        IST  =NDIST (KLAT1)
        IEND =NDIEND(KLAT2)
      ENDIF          

      DO JLEV= NFLEVG,1,-1
        DO JROF=IEND,IST,-1
          PE3Y5 (JROF,JLEV) = PSPD5  (JROF,JLEV  )
          PERR5 (JROF,JLEV) = PSVD5  (JROF,JLEV  )
          PEGHL5(JROF,JLEV) = PSPD5L (JROF,JLEV  )
          PEGHM5(JROF,JLEV) = PSPD5M (JROF,JLEV  )
          PEWW5 (JROF,JLEV) = PSVD5L (JROF,JLEV  )
        ENDDO   
      ENDDO   

      DO JLEV= NFLEVG,1,-1
        DO JROF=IEND,IST,-1
          PSPD0  (JROF,JLEV  )=PSPD0  (JROF,JLEV  )+PE3Y  (JROF,JLEV)
          PE3Y  (JROF,JLEV)=0.
          PSVD0  (JROF,JLEV  )=PSVD0  (JROF,JLEV  )+PERR  (JROF,JLEV)
          PERR  (JROF,JLEV)=0.
          PSPD0L (JROF,JLEV  )=PSPD0L (JROF,JLEV  )+PEGHL (JROF,JLEV)
          PEGHL (JROF,JLEV)=0.
          PSPD0M (JROF,JLEV  )=PSPD0M (JROF,JLEV  )+PEGHM (JROF,JLEV)
          PEGHM (JROF,JLEV)=0.
          PSVD0L (JROF,JLEV  )=PSVD0L (JROF,JLEV  )+PEWW  (JROF,JLEV)
          PEWW  (JROF,JLEV)=0.
        ENDDO  
      ENDDO

      RETURN
      END SUBROUTINE ESTRCPAD
