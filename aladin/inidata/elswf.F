      SUBROUTINE ELSWF(KFIC,KEFLS)

!**** *ELSWF* - Writes in a compacted file.
!     Purpose : Writes the large scale state variable after initialisation in
!     -------   a compacted file.

!** Interface :
!   ----------
!              *CALL* *ELSWF(KFIC,KEFLS)*
!   Explicit arguments :
!   -------------------
!               KFIC  : the number of file
!               KEFLS : first unit number for compacted file after
!                       initialization.
!   Implicit arguments :
!   -------------------
!            file names, dimensions, etc
!   Method.
!   ------
!   Externals.
!   ---------
!               ELSWA3 - for transfering from spectral space to
!                        compacted array holding derivatives
!   Reference.
!   ---------
!        Documentation of ARPEGE/ALADIN
!   Author.
!   ------
!        V. Ivanovici

!   Modifications.
!   -------------
!        Original : 92-06-29
!        Complete rewrite for new coupling, A.Joly, 2/10/92
!        Checked  : 95-06-04  F90-LD
!----------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT
      USE YOMDIM   , ONLY : NDLSUR   ,NFLEV
      USE YEMDIM   , ONLY : NG3D3    ,NG2D3
      USE YEMGT3B  , ONLY : NEDLST
      USE YOMCT0   , ONLY : NFFTCR
      USE YOMFFT   , ONLY : NFFTW
      USE YEMOP    , ONLY : CEFLS


      CHARACTER*3 CLE, CLFLS*16
      REAL ZCAF3(NEDLST*NG3D3*NFLEV+NEDLST*NG2D3)
!----------------------------------------------------------------------

!*    1. Define the name of the compacted file and open it
!        --------------------------------------------------

      IEFLS=KEFLS+KFIC-1
      WRITE(CLE,'(I3.3)') IEFLS
      CLFLS=CEFLS(1:13)//CLE
      ILEN3=NEDLST
!     LENGTH IN CHARACTERS
      ILEN3 = ILEN3*8
      WRITE (NULOUT,*) ' OPENING FILE FOR LBC, UNIT = ',KEFLS
      WRITE (NULOUT,*) ' NEDLST = ',NEDLST,' IFIELDS = ',NG3D3*
     & NFLEV+NG2D3
      WRITE (NULOUT,*) ' ILEN3 = ',ILEN3,' CHARACTERS '
      OPEN (UNIT=KEFLS,FILE=CLFLS,ACCESS='DIRECT',RECL=ILEN3)

!*   2. Filling of array ZCAF3 with E+I area of ZGT0 type variables
!       ------------------------------------------------------------

      IWORK = NDLSUR*NFFTW*NFFTCR
      IFIELD = NG3D3*NFLEV + NG2D3
      ILENS3 = NEDLST*IFIELD
      CALL ELSWA3 (ZCAF3, ILENS3, IWORK )


!*    3. Write the compacted file :
!        -------------------------

      DO JREC = 1, IFIELD
        WRITE(UNIT=KEFLS,REC=JREC)(ZCAF3(JJ+(JREC-1)*NEDLST),
     &   JJ=1,NEDLST)
      ENDDO

      CLOSE(UNIT=KEFLS)

      RETURN
      END SUBROUTINE ELSWF

