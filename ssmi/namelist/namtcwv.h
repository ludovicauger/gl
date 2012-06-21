C
C*    NAMELIST NAMTCWV - SSMI TCWV PARAMETERS
C
C        E. GERARD       ECMWF    01/04/1998  RSLOPE, ROFFSET
C        E. GERARD       ECMWF    24/11/1998  KMODEDV, KDEBUG
C        E. GERARD       ECMWF    29/01/1999  SATID SWITCH
C        E. GERARD       ECMWF    05/05/1999  TPW & WSP ERROR
C        G Kelly                  01/11/1999  add tovs like bias 
C
#ifdef DOC
C
C     NAME            TYPE                  MEANING
C     ----            ----                  -------
C     KMODEDV           I        SSM/I SWITCH
C                                0: COMPUTE BACKGROUND PROFILE RADIANCES 
C                                   FOR BIAS CORRECTION
C                                1: 1DVAR RETRIEVAL + REGRESSION PRODUCTS
C                                2: REGRESSION PRODUCTS ONLY
C                                3: 1DVAR RETRIEVAL + REGRESSION PRODUCTS+bias
C     KDEBUG            I        OUTPUT PRINT OPTION FOR DEBUGGING
C                                -1      : NO OUTPUT
C                                0 --> 3 : MORE AND MORE OUTPUTS
C     RSLOPE            R        SLOPE OF THE TCWV BIAS CORRECTION
C     ROFFSET           R        OFFSET OF THE TCWV BIAS CORRECTION
C     RA_TPW            R        TPW ERROR = RA_TPW *
C     RB_TPW            R            ( TPW - RB_TPW ) +
C     RC_TPW            R                    RC_TPW
C     RA_WSP            R        WSP ERROR = RA_WSP +
C     RB_WSP            R                    RB_WSP * WSP +
C     RC_WSP            R                    RC_WSP * WSP * WSP
C     L241              L        SATID 241 (DMSP-F08) SWITCH
C     L242              L        SATID 242 (DMSP-F09) SWITCH
C     L243              L        SATID 243 (DMSP-F10) SWITCH
C     L244              L        SATID 244 (DMSP-F11) SWITCH
C     L245              L        SATID 245 (DMSP-F12) SWITCH
C     L246              L        SATID 246 (DMSP-F13) SWITCH
C     L247              L        SATID 247 (DMSP-F14) SWITCH
C     L1022             L        SATID 1022 (TRMM) SWITCH
C
#endif
C
      NAMELIST/NAMTCWV/KMODEDV,KDEBUG,RSLOPE,ROFFSET,
     &                 RA_TPW,RB_TPW,RC_TPW,
     &                 RA_WSP,RB_WSP,RC_WSP,
     &                 L241,L242,L243,L244,L245,L246,L247,L1022
C
