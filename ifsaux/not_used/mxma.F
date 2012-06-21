      SUBROUTINE MXMA(SAZ,IACZ,IARZ,SBZ,IBCZ,IBRZ,
     &                SCZ,ICCZ,ICRZ,NRPZ,MZ,NCP)
C
C  Fortran subroutine equivalent to MXMA, made from CRAY MXMA(3SCI)
C
C  It will call SGEMMX
C
C    ______________________________________________________________
C
      REAL SAZ(*),SBZ(*),SCZ(*)
C
      CALL SGEMMX(NRPZ,NCPZ,MZ,
     &            1,SAZ,IACZ,IARZ,SBZ,IBCZ,IBRZ,
     &            0,SCZ,ICCZ,ICRZ) 
C
      RETURN
      END
