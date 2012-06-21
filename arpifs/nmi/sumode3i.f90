      SUBROUTINE SUMODE3I(KVIMOD)


      USE YOMCT0   , ONLY : LIOPIN
      USE YOMDIM   , ONLY : NCMAX    ,NCPEC    ,NCPEC2   ,NUMP
      USE YOMDYN   , ONLY : SIVP
      USE YOMLAP   , ONLY : NACM0    ,MYMS
      USE YOMCST   , ONLY : ROMEGA   ,RA
      USE YOMIOS   , ONLY : NIOPIN   ,NBLIOPI  ,NIOBFPI
      USE YOMPINB  , ONLY : RPINBUF  ,NSTAPINB

#ifdef DOC

!**** *SUMODE3I* - COMPUTE IMPLICIT NORMAL MODES FOR MULTI-LEVEL MODEL

!     PURPOSE. - TO COMPUTE THE IMPLICIT NORMAL MODES FOR A STRETCHED
!     --------   COORDINATE MULTI-LEVEL MODEL ON THE SPHERE.
!              - STORING OF HELP ARRAYS    (IMPLICIT MODES)

!**   INTERFACE.
!     ----------
!        *CALL* *SUMODE3I(KVIMOD)*

!        EXPLICIT ARGUMENTS
!        ------------------
!                          KVIMOD : Number if vertical modes to be catered for.

!        IMPLICIT ARGUMENTS :  in YOMNMI : LTYPGR,... ; FREQ, ...
!        --------------------  in YOMDYN : (SIVP(JK),JK=1,KVIMOD)
!                              in YOMLAP : NACNO(JN),...
!                              in YOMGEM : RSTRET
!                              in YOMLUN : NSPHMO,NHOUMO,NPINMI,NFREQ2,NLTYPE
!                              in YOMCST : ROMEGA,RA,RPI
!                              in YOMGC  : RCOR0,RCOR1
!                                       RCOR0  - EXPANSION OF CORIOLIS PARAMETER
!                                       RCOR1  - EXPANSION OF CORIOLIS PARAMETER
!                        f = 2 * ROMEGA * [ RCOR0 + (SQRT(3) * RCOR1)  * RMU ]

!     METHOD.  SEE DOCUMENTATION.
!     -------

!     EXTERNALS.   MIOBUFR  | MIO subroutines
!     ----------   MIOSREC  | for writing
!                  MIOGETFB | on normal modes (NIOSPH,NIOHOU)
!                  MIOWRITE | or help arrays(NIOPIN) files

!     REFERENCE.
!     ----------

!     AUTHOR.
!     -------
!        LARS ISAKSEN *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 97-05-05 (Split off from of old SUMODE3)
!        Modifications : 97-12-01 P.Moll Correct buffer length (IREC > 2)
!     ---------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)
!     ------------------------------------------------------------------

      REAL ZC(NCPEC2,KVIMOD),ZB(NCPEC2),ZZEPS(NCPEC2)
      REAL ZLOW(NCPEC2),ZDIAG(NCPEC2,KVIMOD),ZUP(NCPEC2),ZG(NCPEC2)
      REAL ZFP(NCPEC),ZFQ(NCPEC)
      REAL ZZK(-NCMAX:NCMAX),ZZP(-NCMAX:NCMAX),ZZQ(-NCMAX:NCMAX)
      REAL ZZF(-NCMAX:NCMAX),ZZG(-NCMAX:NCMAX),ZZH(-NCMAX:NCMAX)
      INTEGER LOC

!     ------------------------------------------------------------------

!*       1.    COMPUTE HELP ARRAYS FOR IMPLICIT NMI
!              ------------------------------------

      ZOM2 = ROMEGA * 2
      ZPS  = 1./(ZOM2*RA)

      ZZEPS(:)=0.
      ZB(:)=0.
      ZLOW(:)=0.
      ZG(:)=0.
      ZUP(:)=0.

      ZZK(0) = 0.
      ZZP(NCMAX) = 0.
      ZZQ(NCMAX) = 0.
      ZZK(NCMAX) = - REAL(NCMAX) / REAL(NCMAX*(NCMAX+1))
      ZZF(NCMAX) = 0.
      ZZG(NCMAX) = 0.
      ZZH(NCMAX) = 0.

!     *** BEGINNING OF OUTER LOOP OVER IM (ZONAL MODES) ***

      IMP_WAVE_LOOP: DO JMLOC=1,NUMP
        IM=MYMS(JMLOC)
        ICMVAL=NACM0(IM)
        ICMVAL1=(NACM0(IM)-1)/2+1

        IF (IM.LT.NCMAX) THEN

!*        1.1   COMPUTE ARRAYS "p", "q" AND "k"  OF  "F" AND "B" OPERATORS
!*              (STORING IN THE REAL PART OF SPECTRAL ORGANIZATION)

          ZZP(IM) = 0.
          IF(IM.NE.0) THEN
            ZZK(IM) = - REAL(IM)/REAL(IM*(IM+1))
          ENDIF
          ZZQ(IM)  =  REAL(IM)/REAL(IM+1)
     &    *SQRT(REAL((IM+1)*(IM+1)-IM*IM)/REAL(4*(IM+1)*(IM+1)-1))
          DO JN=IM+1,NCMAX-1
            ZZP(JN)=  REAL(JN+1) / REAL(JN)
     &        * SQRT(REAL(JN*JN-IM*IM) / REAL(4*JN*JN-1))
            ZZK(JN)=  - REAL(IM) / REAL(JN*(JN+1))
            ZZQ(JN)=  REAL(JN)   / REAL(JN+1)
     &      * SQRT(REAL((JN+1)*(JN+1)-IM*IM)/REAL(4*(JN+1)*(JN+1)-1))
          ENDDO
          ZZP(NCMAX)=  REAL(NCMAX+1) / REAL(NCMAX)
     &    * SQRT(REAL(NCMAX*NCMAX-IM*IM) / REAL(4*NCMAX*NCMAX-1))
          ZZK(NCMAX)= - REAL(IM)/REAL(NCMAX*(NCMAX+1))
          ZZQ(NCMAX)=   0.

!*        1.2   COMPUTE ARRAYS "f", "g", "h"  OF  "F*F" OPERATOR
!*              (STORING IN THE REAL PART OF SPECTRAL ORGANIZATION)

          ZZF(IM) = 0.
          ZZF(IM+1) = 0.
          ZZG(IM) = ZZQ(IM)*ZZP(IM+1)
          ZZG(NCMAX) = ZZP(NCMAX)*ZZQ(NCMAX-1)
          ZZH(NCMAX-1) = 0.
          ZZH(NCMAX) = 0.
          IF(IM.LT.NCMAX-2) THEN
            ZZF(NCMAX)   = ZZP(NCMAX)*ZZP(NCMAX-1)
            ZZF(NCMAX-1) = ZZP(NCMAX-1)*ZZP(NCMAX-2)
            ZZG(IM+1)    = ZZP(IM+1)*ZZQ(IM) + ZZQ(IM+1)*ZZP(IM+2)
            ZZG(NCMAX-1) = ZZP(NCMAX-1)*ZZQ(NCMAX-2)
     &                   + ZZQ(NCMAX-1)*ZZP(NCMAX)
            ZZH(IM)      = ZZQ(IM)*ZZQ(IM+1)
            ZZH(IM+1)    = ZZQ(IM+1)*ZZQ(IM+2)
          ELSEIF(IM.EQ.NCMAX-2) THEN
            ZZF(NCMAX) = ZZP(NCMAX)*ZZP(NCMAX-1)
            ZZG(IM+1) = ZZP(IM+1)*ZZQ(IM) + ZZQ(IM+1)*ZZP(IM+2)
            ZZH(IM) = ZZQ(IM)*ZZQ(IM+1)
          ENDIF
          DO JN=IM+2,NCMAX-2
            ZZF(JN) = ZZP(JN)*ZZP(JN-1)
            ZZG(JN) = ZZP(JN)*ZZQ(JN-1) + ZZQ(JN)*ZZP(JN+1)
            ZZH(JN) = ZZQ(JN)*ZZQ(JN+1)
          ENDDO

!*        1.3   SET UP IMPLICIT NMI ORGANIZATION OF HELP ARRAYS

!         Parts of operators acting on real (J2=1) or imaginary (J2=2)
!         coefficients of model state variables (implicit organisation)  :

          IJ=ICMVAL-1
          DO J2=1,MIN(1,IM)+1

!           All JN with same parity as IM :

            DO JN=IM,NCMAX,2
              IJ=IJ+1
              ZZEPS(IJ)=SQRT(REAL(JN*(JN+1)))
              ZB  (IJ)=ZZK(JN)
              ZLOW(IJ)=ZZF(JN)
              ZG  (IJ)=ZZG(JN)
              ZUP (IJ)=ZZH(JN)
            ENDDO

!           All JN  with oposite parity :

            DO JN=IM+1,NCMAX,2
              IJ=IJ+1
              ZZEPS(IJ)=SQRT(REAL(JN*(JN+1)))
              ZB  (IJ)=ZZK(JN)
              ZLOW(IJ)=ZZF(JN)
              ZG  (IJ)=ZZG(JN)
              ZUP (IJ)=ZZH(JN)
            ENDDO
          ENDDO

          DO JN=IM,NCMAX
            ZFP (ICMVAL1-IM+JN)=ZZP(JN)
            ZFQ (ICMVAL1-IM+JN)=ZZQ(JN)
          ENDDO
        ELSE
          ZZEPS(ICMVAL)   = SQRT( REAL(NCMAX*(NCMAX+1)) )
          ZZEPS(ICMVAL+1) = SQRT( REAL(NCMAX*(NCMAX+1)) )
          ZB   (ICMVAL)   = - REAL(NCMAX) / REAL(NCMAX*(NCMAX+1))
          ZB   (ICMVAL+1) = - REAL(NCMAX) / REAL(NCMAX*(NCMAX+1))
          ZLOW (ICMVAL)   = 0.
          ZLOW (ICMVAL+1) = 0.
          ZG   (ICMVAL)   = 0.
          ZG   (ICMVAL+1) = 0.
          ZUP  (ICMVAL)   = 0.
          ZUP  (ICMVAL+1) = 0.
        ENDIF

      ENDDO IMP_WAVE_LOOP

!*    1.4   COMPUTE ARRAYS  "eps"  AND    " g + eps*eps "
!*          OF OPERATORS    " C "  AND  diag(" F*F + C*C ")

      DO JK=1,KVIMOD
        ZPHI=SIVP(JK)
        DO JJ=1,NCPEC2
          ZC(JJ,JK)=ZZEPS(JJ)*SQRT(ZPHI)*ZPS
          ZDIAG(JJ,JK)=ZG(JJ)+ZZEPS(JJ)*ZZEPS(JJ)*ZPHI*ZPS*ZPS
        ENDDO
      ENDDO

!     ------------------------------------------------------------------


!*    2.    STORING OF HELP ARRAYS (IMPLICIT NMI)
!           -------------------------------------

!*    2.1   IF "LCOIMP"=.TRUE. :

      IF (LIOPIN) THEN
        IMAXRECS=5+2*KVIMOD
        CALL MIOBUFR(NIOPIN,NIOBFPI,ZDUM,ZDUM,NBLIOPI)
        CALL MIOSREC(NIOPIN,0,0,IMAXRECS,0,0)
      ENDIF

      IRLEN=((NCPEC-1)/512+1)*512
      IREC=1
      IF (LIOPIN) THEN
        IBUF=LOC(ZFP)
        CALL MIOWRITE(NIOPIN,IREC,IRLEN,IBUF,'WAIT')
      ELSE
        DO J=1,NCPEC
          RPINBUF(NSTAPINB(IREC)+J)=ZFP(J)
        ENDDO
      ENDIF
      IREC=2
      IF (LIOPIN) THEN
        IBUF=LOC(ZFQ)
        CALL MIOWRITE(NIOPIN,IREC,IRLEN,IBUF,'WAIT')
      ELSE
        DO J=1,NCPEC
          RPINBUF(NSTAPINB(IREC)+J)=ZFQ(J)
        ENDDO
      ENDIF

      IRLEN=((NCPEC2-1)/512+1)*512
      IREC=3
      IF (LIOPIN) THEN
        IBUF=LOC(ZB)
        CALL MIOWRITE(NIOPIN,IREC,IRLEN,IBUF,'WAIT')
      ELSE
        DO J=1,NCPEC2
          RPINBUF(NSTAPINB(IREC)+J)=ZB(J)
        ENDDO
      ENDIF
      IREC=4
      IF (LIOPIN) THEN
        IBUF=LOC(ZLOW)
        CALL MIOWRITE(NIOPIN,IREC,IRLEN,IBUF,'WAIT')
      ELSE
        DO J=1,NCPEC2
          RPINBUF(NSTAPINB(IREC)+J)=ZLOW(J)
        ENDDO
      ENDIF
      IREC=5
      IF (LIOPIN) THEN
        IBUF=LOC(ZUP)
        CALL MIOWRITE(NIOPIN,IREC,IRLEN,IBUF,'WAIT')
      ELSE
        DO J=1,NCPEC2
          RPINBUF(NSTAPINB(IREC)+J)=ZUP(J)
        ENDDO
      ENDIF

      DO JK=1,KVIMOD
        IREC=IREC+1
        IF (LIOPIN) THEN
          IBUF=LOC(ZC)+(JK-1)*NCPEC2
          CALL MIOWRITE(NIOPIN,IREC,IRLEN,IBUF,'WAIT')
        ELSE
          DO J=1,NCPEC2
            RPINBUF(NSTAPINB(IREC)+J)=ZC(J,JK)
          ENDDO
        ENDIF
        IREC=IREC+1
        IF (LIOPIN) THEN
          IBUF=LOC(ZDIAG)+(JK-1)*NCPEC2
          CALL MIOWRITE(NIOPIN,IREC,IRLEN,IBUF,'WAIT')
        ELSE
          DO J=1,NCPEC2
            RPINBUF(NSTAPINB(IREC)+J)=ZDIAG(J,JK)
          ENDDO
        ENDIF
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUMODE3I
