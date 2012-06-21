       SUBROUTINE SETC(XLAT,XLON,PROFB,KSFTYP,C,CREL)
C
C ROUTINE.
C --------
C     SETC    
C
C PURPOSE.
C --------
C     ROUTINE CALLED BY VARAN TO SELECT APPROPRIATE BACKGROUND 
C     ERROR COVARIANCE FOR THE 1DVAR ANALYSIS
C
C INTERFACE.
C ----------
C     CALL SETC(XLAT,XLON,PROFB,KSFTYP,C,CREL)
C
C INPUT.
C ------
C   XLAT   - TOVS lat         
C   XLON   - TOVS lon         
C   PROFB  - model background profile
C   KSFTYP - TOVS surface type (0=land/1=sea)
C
C OUTPUT.
C -------
C   C      - background error covariance                       
C   CREL   - damped  background error covariance                       
C
C EXTERNALS.
C ----------
C       NONE   
C
C AUTHOR.
C -------
C Tony McNally (July 95)
C
C
C
      PARAMETER (JPTLNPF=67)
      PARAMETER (JPTCHAN=27)
C
C     Array and variable declaration
C     ==============================
      DIMENSION
     * FCBKERR(62,62),C(JPTLNPF,JPTLNPF),CREL(JPTLNPF,JPTLNPF),
     * POLFAC(JPTLNPF),XMULT(JPTLNPF),CSTLIM(JPTCHAN),PROFB(JPTLNPF)
C
C     Common statements
C     -----------------
      COMMON /COMBKER/FCBKERR
      COMMON /COMAUXDV/YEMDMP,YNCDMP,YPCDMP,YO3DMP,CSTLIM,ICNVLIM
C
C     Data statements
C     ---------------
      DATA POLFAC/10*1.0,0.5,29*1.0,27*1.0/
C
C
C     1.0  Build up large matrix from small CF72
C     ==========================================
      DO I=1,67
      DO J=1,67
      IF (I.LT.60.AND.J.LT.60) THEN
      C(I,J)=FCBKERR(I,J)
      CREL(I,J)=FCBKERR(I,J)
      ELSE
      C(I,J)=0.0
      CREL(I,J)=0.0
      ENDIF
      END DO  
      END DO  
      C(60,60)=0.0     !ozone background error variance
      C(61,61)=0.0     !cloud pressure error variance
      C(62,62)=0.0     !cloud amount error variance
      C(63,63)=0.0     !msu surface emissivity variance
C
C
C     2.0  Apply damping factors to unstable parameters
C     =================================================
      CREL(60,60)=C(60,60)*YO3DMP*YO3DMP
      CREL(61,61)=C(61,61)*YPCDMP*YPCDMP
      CREL(62,62)=C(62,62)*YNCDMP*YNCDMP
      CREL(63,63)=C(63,63)*YEMDMP*YEMDMP
C
C
C     3.0  Fix unused parameters to arbitrary background values
C     =========================================================
      DO I=64,67
      C(I,I)=0.0
      CREL(I,I)=0.0
      END DO  
C
C
C     4.0  Inflate errors south of 50 deg
C     ===================================
      DO II=1,67
      XMULT(II)=1.0
      END DO  
      IF (XLAT.LE.-50.) THEN
      DO II=11,40
      XMULT(II)=MIN( (1.0-(XLAT+50.)/10.) , 3.) *POLFAC(II)
      END DO   
      ENDIF
      DO I=1,67
      DO J=1,67
      IF (I.NE.J) THEN
      IF (I.GE.60.OR.J.GE.60) THEN
      C(I,J)=0.0
      CREL(I,J)=0.0
      ENDIF
      ENDIF
      C(I,J)=C(I,J)*XMULT(I)*XMULT(J)
      CREL(I,J)=CREL(I,J)*XMULT(I)*XMULT(J)
      END DO  
      END DO  
C
C
C     5.0  Inflate surface error for land or sea ice
C     ==============================================
      IF (KSFTYP.EQ.0) THEN
      C(56,56)=16.0
      C(58,58)=20.25
      CREL(56,56)=16.0
      CREL(58,58)=20.25
C     PRINT*,'LAND SURFACE FORECAST ERROR INFLATED ',XLAT,XLON
      ENDIF
      IF (KSFTYP.EQ.1.AND.PROFB(58).LE.271.45) THEN
      C(56,56)=16.0
      C(58,58)=20.25
      CREL(56,56)=16.0
      CREL(58,58)=20.25
C     PRINT*,'SEA ICE SURFACE FORECAST ERROR INFLATED ',XLAT,XLON
      ENDIF
C
C
C     6.0  End of routine
C     ===================
      RETURN
      END
