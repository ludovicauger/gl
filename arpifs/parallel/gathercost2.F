      SUBROUTINE GATHERCOST2(PFSPALT,PFSPSUR,PSPALTG,PSPSURG)

!**** *GATHERCOST2*  - Gather partitioned spectral cost function contributions

!     Purpose.
!     --------
!           Build up global spectral cost function arrays.
!           The global versions will be available on all PE's.
!           This is done in a reproducible manner.

!**   Interface.
!     ----------
!        *CALL* *GATHERCOST2(PFSPALT,PFSPSUR,PSPALTG,PSPSURG)

!        Explicit arguments :
!        --------------------
!        PFSPALT(NFLEVL,NF3D,NUMP)    : Local part of ALT cost function
!        PFSPSUR(NFD2D,NUMP)          : Local part of SUR cost function
!        PSPALTG(NFLEVL,NF3D,0:NSMAX) : Global version of cost function
!        PSPSURG(NFD2D,0:NSMAX)       : Global version of cost function

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        MPE_SEND, MPE_RECV  -  Communication interface

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Lars Isaksen *ECMWF*

!     Modifications.
!     --------------
!        Original   : 96-04-04
!        L. Isaksen : 96-07-07
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NF3D     ,NFD2D    ,
     &            NSMAX    ,NUMP
      USE YOMCT0   , ONLY : NPROC    ,NPROCA
      USE YOMLAP   , ONLY : MYMS
      USE YOMMP    , ONLY : NPRCIDS  ,NCOSTLAG ,NUMPP    ,NPTRMS   ,
     &            NALLMS   ,NUMLL    ,NPTRLL   ,MYLEVS   ,MYSENDG  ,
     &            MYRECVG
      USE YOMMPI   , ONLY : MREALT
      USE YOMTAG   , ONLY : MTAGCOST

      IMPLICIT LOGICAL(L)
      REAL,INTENT(IN)  :: PFSPALT(:,:,:)
      REAL,INTENT(IN)  :: PFSPSUR(:,:)
      REAL,INTENT(OUT) :: PSPALTG(NFLEVG,NF3D,0:NSMAX)
      REAL,INTENT(OUT) :: PSPSURG(NFD2D,0:NSMAX)
! === END OF INTERFACE BLOCK ===

      REAL ZCOMSEND(NFLEVL*NF3D*NUMP+NFD2D*NUMP)
      REAL ZCOMRECV(NFLEVG*NF3D*(NSMAX+1)+NFD2D*(NSMAX+1))
!     ------------------------------------------------------------------

      ISENDLEN=SIZE(ZCOMSEND)
      IRECVLEN=SIZE(ZCOMRECV)

!     1.    Store this PE's cost function contributions in global array
!           ----------------------------------------------------------

      II=0
      DO JMLOC=1,NUMP
        IM=MYMS(JMLOC)
        DO JFLD=1,NF3D
          DO JLEV=1,NFLEVL
            ILEV=MYLEVS(JLEV)
            PSPALTG(ILEV,JFLD,IM)=PFSPALT(JLEV,JFLD,JMLOC)
            II=II+1
            ZCOMSEND(II)=PFSPALT(JLEV,JFLD,JMLOC)
          ENDDO
        ENDDO
        DO JFLD=1,NFD2D
          PSPSURG(JFLD,IM)=PFSPSUR(JFLD,JMLOC)
          II=II+1
          ZCOMSEND(II)=PFSPSUR(JFLD,JMLOC)
        ENDDO
      ENDDO

!     2.    Send local spectral arrays to all other PEs
!           -------------------------------------------

      ITAG=MTAGCOST+2
      DO JROC=1,NPROC-1+NCOSTLAG

        IF (JROC.LT.NPROC) THEN
          ISEND=MYSENDG(JROC)
          CALL MPE_SEND(ZCOMSEND,ISENDLEN,MREALT,NPRCIDS(ISEND),ITAG,0,
     &       0,0,IERR)
          IF (IERR.LT.0) CALL ABOR1(' GATHERCOST2 : ERROR IN MPE_SEND')
        ENDIF

        IF (JROC.GT.NCOSTLAG) THEN
          IRECV=MYRECVG(JROC)
          CALL MPE_RECV(ZCOMRECV,IRECVLEN,MREALT,NPRCIDS(IRECV),
     &                   ITAG,0,0,0,ILREC,IRECVID,ITAGR,IERR)
          IF (IERR.LT.0) CALL ABOR1(' GATHERCOST2 : ERROR IN MPE_RECV')

          IRECVSETA=MOD(IRECVID-1,NPROCA)+1
          IRECVSETB=(IRECVID-1)/NPROCA+1
          IRECVNUMP=NUMPP(IRECVSETA)
          IRECVLEV=NUMLL(IRECVSETB)
          IF (ILREC.NE.IRECVLEV*NF3D*IRECVNUMP+NFD2D*IRECVNUMP)
     &      CALL ABOR1('GATHERCOST2: RECEIVED MESSAGE HAS WRONG LENGTH')

!  Extract received message and place it in the global arrays

          II=0
          DO JMLOC=1,IRECVNUMP
            IM=NALLMS(NPTRMS(IRECVSETA)-1+JMLOC)
            DO JFLD=1,NF3D
              DO JLEV=1,IRECVLEV
                ILEV=NPTRLL(IRECVSETB)-1+JLEV
                II=II+1
                PSPALTG(ILEV,JFLD,IM)=ZCOMRECV(II)
              ENDDO
            ENDDO
            DO JFLD=1,NFD2D
              II=II+1
              PSPSURG(JFLD,IM)=ZCOMRECV(II)
            ENDDO
          ENDDO

        ENDIF
      ENDDO

      RETURN
      END SUBROUTINE GATHERCOST2
