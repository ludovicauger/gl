      SUBROUTINE RECVNORMS(PVNORMG,PDNORMG,PTHERNG,PPNORMG,PENORMG)

!**** *RECVNORMS*  Receives local contributions for global spectral 
!                  energy calculations on the io master PE


!     Purpose.
!     --------


!**   Interface.
!     ----------
!        *CALL* *RECVNORMS(...)*

!        Explicit arguments : 
!        -------------------- 
!         PVNORMG,PDNORMG,PTHERNG,PPNORMG,PENORMG - global norms

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        MPE_RECV  -  Communication interface

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Lars Isaksen *ECMWF*

!     Modifications.
!     --------------
!        Original: 96-05-05 
!     ------------------------------------------------------------------


      USE YOMCT0   , ONLY : NPROC    ,NPROCA
      USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NFTHER   ,NSMAX    ,NUMP
      USE YOMMP    , ONLY : MYSETA   ,MYSETB   ,NUMPP    ,NPTRMS   ,
     &            NALLMS   ,NUMLL    ,NPTRLL   ,NPSURF
      USE YOMTAG   , ONLY : MTAGNORMS
      USE YOMMPI   , ONLY : MREALT

      IMPLICIT LOGICAL (L)

      REAL, INTENT(OUT) :: PVNORMG(NFLEVG,0:NSMAX)
      REAL, INTENT(OUT) :: PDNORMG(NFLEVG,0:NSMAX)
      REAL, INTENT(OUT) :: PENORMG(NFLEVG,0:NSMAX), PPNORMG(0:NSMAX) 
      REAL, INTENT(OUT) :: PTHERNG(NFLEVG,0:NSMAX,NFTHER)

      REAL ZBUF((NSMAX+1)*(3*NFLEVG+NFTHER*NFLEVG+1))

      IBUFLEN=(NSMAX+1)*(3*NFLEVG+NFTHER*NFLEVG+1)

!  IO master PE receives data from all other PE's

      ITAG=MTAGNORMS
      DO JROC=1,NPROC
        IF (JROC.LT.NPROC) THEN
          CALL MPE_RECV(ZBUF,IBUFLEN,MREALT,-1,ITAG,0,0,0,ILREC,IRECVID,
     &                  ITAGR,IERR)
          IF (IERR.LT.0) CALL ABOR1('RECVNORMS: ERROR IN MPE_RECV')

          IRECVSETA=MOD(IRECVID-1,NPROCA)+1
          IRECVSETB=(IRECVID-1)/NPROCA+1
          IRECVNUMP=NUMPP(IRECVSETA)
          IRECVLEV=NUMLL(IRECVSETB)
        ELSE

!   Copy local contribution from local to global array

          IRECVSETA=MYSETA
          IRECVSETB=MYSETB
          IRECVNUMP=NUMP
          IRECVLEV=NFLEVL
        ENDIF

!  Retrieve data from communication buffer into global arrays

        I=0
        DO JMLOC=1,IRECVNUMP
          IM=NALLMS(NPTRMS(IRECVSETA)-1+JMLOC)
          DO JLEV=1,IRECVLEV
            ILEV=NPTRLL(IRECVSETB)-1+JLEV
            I=I+1
            PVNORMG(ILEV,IM)=ZBUF(I)
            I=I+1
            PVNORMG(ILEV,IM)=ZBUF(I)
            I=I+1
            PVNORMG(ILEV,IM)=ZBUF(I)
          ENDDO
        ENDDO
        DO JVAR=1,NFTHER
          DO JMLOC=1,IRECVNUMP
            IM=NALLMS(NPTRMS(IRECVSETA)-1+JMLOC)
            DO JLEV=1,IRECVLEV
              ILEV=NPTRLL(IRECVSETB)-1+JLEV
              I=I+1
              PTHERNG(ILEV,IM,JVAR)=ZBUF(I)
            ENDDO
          ENDDO
        ENDDO
        IF (NPSURF(IRECVSETB).EQ.1) THEN
          DO JMLOC=1,IRECVNUMP
            IM=NALLMS(NPTRMS(IRECVSETA)-1+JMLOC)
            I=I+1
            PPNORMG(IM)=ZBUF(I)
          ENDDO
        ENDIF
      ENDDO

      RETURN
      END SUBROUTINE RECVNORMS
