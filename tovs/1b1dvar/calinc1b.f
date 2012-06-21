      SUBROUTINE CALINC1B(C,CREL,XKT,ETB,KCHAN,NCHAN,LNPF,DRAD,PROFB,
     *                    PROFN,DPROF)
C
C ROUTINE.
C --------
C     CALINC 
C
C PURPOSE.
C --------
C     ROUTINE CALLED BY VARAN TO CALCULATE PROFILE ADJUSTMENTS
C     FOR A GIVEN VECTOR OF RADIANCE (TB) DEPARTURES USING NEWTONIAN
C     ITERATION TO MINIMIZE A COST FUNCTION (ROGERS 76 FORMULATION)
C
C DX = (XB-X(N)).I'+[C.XK(TR).(XK.C.XK(TR)+E)-1].[YM-Y(X(N))-XK.(XB-X(N)] 
C
C    where I' -  diagonal matrix with I'(J,J) = CREL(J,J)/C(J,J)
C
C INTERFACE.
C ----------
C     CALL CALINC1B(C,CREL,XKT,ETB,KCHAN,NCHAN,LNPF,DRAD,PROFB,
C    *           PROFN,DPROF)
C
C
C INPUT.
C ------
C   C     -  background error covariance           
C   CREL  -  damped background error covariance
C   XKT    - transpose of Jacobian matrix
C   ETB   -  brightness temperature error covariance matrix   
C   KCHAN -  indices of adjusting TOVS channels
C   NCHAN -  number of adjusting channels
C   DRAD  -  vector of brightness temperature departures 
C   PROFB -  background profile vector
C   PROFN -  current profile vector
C
C
C OUTPUT.
C -------
C   DPROF  - vector of profile adjustments PROF(n+1) = PROF(n) + DPROF
C
C
C EXTERNALS.
C ----------
C       DMPROD- matrix manipulation routine               
C       DPOTRF/SPOTRF - Choleski decompose (LAPACK)
C       DPOTRS/SPOTRS - Back-substitution  (LAPACK)
C
C AUTHOR.
C -------
C Tony McNally (July 95)
C
C
C     Array and variable declaration
C     ==============================
      DIMENSION 
     * C(LNPF,LNPF),CREL(LNPF,LNPF),
     * XK(NCHAN,LNPF),XKT(LNPF,NCHAN),
     * ETB(NCHAN,NCHAN),DRAD(NCHAN),PROFB(LNPF),
     * PROFN(LNPF),DPROF(LNPF),KCHAN(NCHAN)
C
      DIMENSION 
     * W1(LNPF,NCHAN),W2(NCHAN,NCHAN),
CEA  * W3(LNPF,NCHAN),WK1(NCHAN),WK2(NCHAN),
     * DRADN(NCHAN),DPFN(LNPF),DPFN2(LNPF) 

      DOUBLE_PRECISION :: DL_DOUBLE
      REAL    :: Z_REAL
C
C      Initialize work arrays
C      ----------------------
       W1(:,:)=0.0    
       W2(:,:)=0.0    
CEA    W3(:,:)=0.0    
CEA    WK1(:)=0.0    
CEA    WK2(:)=0.0    
       DPFN(:)=0.0    
       DPFN2(:)=0.0    
       DPROF(:)=0.0    
C
C      1.0 Compute generalized inverse W3
C      ==================================
C
C      Re-transpose input Jacobian
C      ---------------------------
       CALL DMTRAN(XKT,XK,LNPF,NCHAN)
C
C      Form product W1 = C.XK(TR)
C      -------------------------
       CALL DMPROD(CREL,XKT,W1,LNPF,LNPF,NCHAN)
C
C      Form product W2 = XK.C.XK(TR)
C      ---------------------------
       CALL DMPROD(XK,W1,W2,NCHAN,LNPF,NCHAN)
C
C      Form sum W2 = XK.C.XK(TR)+E
C      ---------------------------
       CALL DMADD(W2,ETB,NCHAN,NCHAN)
C
C      Form inverse W2 = [XK.C.XK(TR)+E]-1
C      -----------------------------------
CEA    CALL DMINV(W2,NCHAN,DET,WK1,WK2)
C
C      Form sum W3 = C.XK(T).[XK.C.XK(T) + E]-1
C      ----------------------------------------
CEA    CALL DMPROD(W1,W2,W3,LNPF,NCHAN,NCHAN)
C
C
C      2.0 Compute departure vectors
C      =============================
C
C      Background profile departure of PROFN
C      -------------------------------------
       DO I=1,63 !ignore clamped profile elements
       DPFN(I)=PROFB(I)-PROFN(I)
       IF (I.GE.60) DPFN(I)=DPFN(I)*CREL(I,I)/C(I,I)
       END DO   
C
C      Form product  DRADN = XK.(XB-X(N))
C      ---------------------------------
       CALL DMPROD(XK,DPFN,DRADN,NCHAN,LNPF,1)
C
C      Form difference DRAD  = YM - Y(X(N)) - XK.(XB-X(N))
C      --------------------------------------------------
       CALL DMSUB(DRAD,DRADN,NCHAN,1)
C
C      Solve for W2-1 . DRAD, result in DRAD
C      ---------------------------------------
       INFO=0
       IF (KIND(DL_DOUBLE) == KIND(Z_REAL)) THEN
         CALL DPOTRF('L',NCHAN,W2,NCHAN,INFO)
       ELSE
         CALL SPOTRF('L',NCHAN,W2,NCHAN,INFO)
       ENDIF
       IF(INFO.NE.0) STOP 'CALINC: CHOLESKI ERROR'

       IF (KIND(DL_DOUBLE) == KIND(Z_REAL)) THEN
         CALL DPOTRS('L',NCHAN,1,W2,NCHAN,DRAD,NCHAN,INFO)
       ELSE
         CALL SPOTRS('L',NCHAN,1,W2,NCHAN,DRAD,NCHAN,INFO)
       ENDIF
       IF(INFO.NE.0) STOP 'CALINC: INVERSION ERROR'
C
C      DPFN2=W1 . [W2-1 . (YM-Y(X(N))-XK.(XB-X(N))] = W1 . DRAD
C      --------------------------------------------------------
       CALL DMPROD(W1,DRAD,DPFN2,LNPF,NCHAN,1)
C
C      Form product DPFN2=W3 .(YM-Y(X(N))-XK.(XB-X(N))
C      ----------------------------------------------
CEA    CALL DMPROD(W3,DRAD,DPFN2,LNPF,NCHAN,1)
C
C      Form sum DPROF=(X-XB)I'+ W3 . (YM-Y(X(N))-XK.(XB-X(N) )
C      ------------------------------------------------------
       CALL DMADD(DPFN,DPFN2,LNPF,1)
       CALL DMCOPY(DPFN,DPROF,LNPF,1)
C
C      3.0 End of routine
C      ==============       
       RETURN
       END
