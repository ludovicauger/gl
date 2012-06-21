      MODULE YOMTCWV

      IMPLICIT NONE


!*    YOMTCWV - VARIOUS SSMI TCWV PARAMETERS

!          E. GERARD       ECMWF    01/04/1998  RSLOPE, ROFFSET
!          E. GERARD       ECMWF    24/11/1998  KMODEDV, KDEBUG
!          E. GERARD       ECMWF    29/01/1999  SATID SWITCH
!          E. GERARD       ECMWF    05/05/1999  TPW & WSP ERROR

!     NAME            TYPE          MEANING
!     ----            ----          -------
!     KMODEDV           I        SSM/I SWITCH
!                                0: COMPUTE BACKGROUND PROFILE RADIANCES
!                                   FOR BIAS CORRECTION
!                                1: 1DVAR RETRIEVAL + REGRESSION PRODUCTS
!                                2: REGRESSION PRODUCTS ONLY
!     KDEBUG            I        OUTPUT PRINT OPTION FOR DEBUGGING
!                                -1      : NO OUTPUT
!                                0 --> 3 : MORE AND MORE OUTPUTS  
!     RSLOPE            R        SLOPE OF THE TCWV BIAS CORRECTION
!     ROFFSET           R        OFFSET OF THE TCWV BIAS CORRECTION
!     RA_TPW            R        TPW ERROR = RA_TPW *
!     RB_TPW            R            ( TPW - RB_TPW ) +
!     RC_TPW            R                    RC_TPW
!     RA_WSP            R        WSP ERROR = RA_WSP +
!     RB_WSP            R                    RB_WSP * WSP +
!     RC_WSP            R                    RC_WSP * WSP * WSP
!     L241              L        SATID 241 (DMSP-F08) SWITCH
!     L242              L        SATID 242 (DMSP-F09) SWITCH
!     L243              L        SATID 243 (DMSP-F10) SWITCH
!     L244              L        SATID 244 (DMSP-F11) SWITCH
!     L245              L        SATID 245 (DMSP-F12) SWITCH
!     L246              L        SATID 246 (DMSP-F13) SWITCH
!     L247              L        SATID 247 (DMSP-F14) SWITCH
!     L1022             L        SATID 1022 (TRMM) SWITCH

      INTEGER KMODEDV
      INTEGER KDEBUG
      REAL RSLOPE 
      REAL ROFFSET
      REAL RA_TPW,RB_TPW,RC_TPW
      REAL RA_WSP,RB_WSP,RC_WSP
      LOGICAL L241,L242,L243,L244,L245,L246,L247,L1022

!-----------------------------------------------------------------------

      END MODULE YOMTCWV



