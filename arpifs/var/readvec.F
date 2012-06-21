      SUBROUTINE READVEC (cdfile,pritz)

!*** *READVEC*

!   Purpose.
!   --------
!      To read a GRIB-format vector into SPA3 and SPA2

!   Interface.
!   ----------

!      CALL READVEC (CDFILE)

!   Explicit Inputs:
!                     cdfile  -- name of file containing the vector
!   Explicit Output:
!                     pritz   -- optional argument. Used to return the
!                                ritz value of a singular vector

!   Externals.
!   ----------

!   Reference.
!   ----------

!   Author.
!   -------
!      Mike Fisher *ECMWF*

!   Modifications.
!   --------------
!      Original 21/11/95
!      29/01/97 -- message passing

!-----------------------------------------------------------------------


      USE YOMMSC   , ONLY : NINTLEN
      USE YOMCT0   , ONLY : NPROC    ,LMESSP
      USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NSMAX    ,NSPEC2G  ,NUMP
      USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPT      ,SPQ      ,SPSP
      USE YOMLUN   , ONLY : NULOUT
      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,MYLEVS
      USE YOMMPI   , ONLY : MINTET
      USE YOMLAP   , ONLY : NASM0    ,MYMS
      USE YOMTAG   , ONLY : MTAGREADVEC
      USE YOMGRB   , ONLY : NGRBVO   ,NGRBD    ,NGRBT    ,NGRBQ    
     &           ,NGRBLNSP

      implicit logical (l)
      CHARACTER*(*) cdfile
      REAL, INTENT(OUT), OPTIONAL :: pritz

! === END OF INTERFACE BLOCK ===

      PARAMETER (jpncodes=5)
      INTEGER isec0(2),isec1(512),isec2(512),isec3(2),isec4(512),
     &        igrib(NSPEC2G)
      REAL    zsec2(512),zsec3(512),zfpdat(NSPEC2G)
      INTEGER, DIMENSION(jpncodes) :: icodes
      LOGICAL llfound((jpncodes-1)*NFLEVG +1)

      icodes=(/NGRBVO,NGRBD,NGRBT,NGRBQ,NGRBLNSP/)


      inwanted = (jpncodes-1)*NFLEVG +1

!--- processor 1 does the IO

      if (.not.LMESSP .or. MYPROC.eq.1) then

!--- open the file

        call pbopen (iunit,cdfile,'r',ierr)
        if (ierr.ne.0) then
          write (NULOUT,*) 'Error in readvec. Can''t open file ',cdfile
          call ABOR1 ('READVEC CAN''T OPEN FILE')
        endif

        llfound(:) = .false.
        infound = 0

        reading_loop : DO

!--- read the file

          call pbgrib (iunit,igrib,NSPEC2G*NINTLEN,iout,ierr)
          if (ierr.eq.-1) then
            EXIT reading_loop
          else if (ierr.ne.0) then
            write (NULOUT,*) 'Error ',ierr,' in readvec, file=',cdfile
            call ABOR1 ('READVEC CAN''T READ FILE')
          endif

!--- decode GRIB sections 0,1 and 2

          iret  = 0
          ilenp = NSPEC2G
          ileng = NSPEC2G
          call GRIBEX (isec0,isec1,isec2,zsec2,isec3,zsec3,isec4,
     &                 zfpdat,ilenp,igrib,ileng,iword,'I',ierr)
          if (ierr.gt.0) then
            write (NULOUT,*) 'Error in readvec. GRIBEX returns code ',
     &       ierr,' for file ',cdfile
            call ABOR1 ('READVEC CAN''T DECODE FILE')
          endif

!--- is this field wanted?

          ilev  = isec1(8)
          icode = isec1(6)

          llwanted = .false.
          do j=1,jpncodes
            if (icode.eq.icodes(j)) then
              llwanted=.true.
              EXIT
            endif
          enddo
          if (.not.llwanted) CYCLE reading_loop

          if (icodes(j).eq.NGRBLNSP) then
            ifield = inwanted
          else
            ifield = ilev+NFLEVG*(j-1)
          endif

          infound = infound+1
          llfound(ifield) = .true.

!--- send the field to the other processes

          if (LMESSP) then
            itag  = MTAGREADVEC + infound
            iblen = NSPEC2G

            do jproc=2,NPROC
              call MPE_SEND (igrib,iblen,MINTET,NPRCIDS(jproc),itag,
     &                       0,0,0,ierr)
              if (ierr.lt.0) call ABOR1('READVEC : ERROR IN MPE_SEND')
            enddo
          endif

!--- decode and store in SP3 or SPA2

          call DECODE

        ENDDO reading_loop

        call pbclose (iunit,ierr)

      else

!--- non-IO processors simply recieve fields and decode them

        do jget=1,inwanted
          itag = MTAGREADVEC + jget
          iblen = NSPEC2G

          call MPE_RECV (igrib,iblen,MINTET,NPRCIDS(1),itag,0,0,0,
     &                   imsglen,isendr,itagr,ierr)
          if (ierr.lt.0) call ABOR1('READVEC : ERROR IN MPE_RECV')
          if (imsglen.ne.iblen) call ABOR1 ('READVEC: RECEIVED'//
     &                              ' MESSAGE LENGTH OF WRONG SIZE')

          call DECODE
        enddo
      endif

!-- get the eigenvalue for the singular vector

      if (PRESENT(pritz)) pritz = isec1(55)*exp( log(10.)*isec1(54) )

!-- close file and check that all the fields have been read

      if (MYPROC.eq.1) then

        if (infound .ne. inwanted) then
          write (NULOUT,*) 'Error - readvec failed to find some fields'
          write (NULOUT,*) 'Found ',infound,' fields, wanted ',inwanted
          write (NULOUT,*) 'llfound=',llfound
          call ABOR1 ('readvec failed to find some fields')
        endif
      endif

      return

      CONTAINS
      SUBROUTINE DECODE

!--- decode GRIB

      USE YOMMSC
      USE YOMCT0
      USE YOMDIM
      USE YOMSP
      USE YOMLUN
      USE YOMMP
      USE YOMMPI
      USE YOMLAP
      USE YOMTAG

      IMPLICIT NONE

      INTEGER iasm0, ilevl, im, inm, inm2, jir, jmloc, jn
      LOGICAL llocal
      REAL zz
      
      iret  = 0
      ilenp = NSPEC2G
      ileng = NSPEC2G
      call GRIBEX (isec0,isec1,isec2,zsec2,isec3,zsec3,isec4,
     & zfpdat,ilenp,igrib,ileng,iword,'D',ierr)
      if (ierr.gt.0) then
        write (NULOUT,*) 'Error in readvec. GRIBEX returns code ',
     &   ierr,' for file ',cdfile
        call ABOR1 ('READVEC CAN''T DECODE FILE')
      endif

      ilev  = isec1(8)
      icode = isec1(6)

      llocal=.false.
      do j=1,NFLEVL
        if (ilev.eq.MYLEVS(j)) then
          llocal=.true.
          ilevl=j
          EXIT
        endif
      enddo

      if (llocal) then

!--- store in SPA3 or SPA2, truncating or padding with zero as necessary

        do jmloc=1,NUMP
          im=MYMS(jmloc)
          iasm0 = 1+(isec2(2)+1   )*(isec2(2)+2   )
     &     -(isec2(2)+1-im)*(isec2(2)+2-im)

          do jir=0,MIN(1,im)
            do jn=im,NSMAX
              inm  = NASM0(im)+(jn-im)*2+jir
              inm2 = iasm0    +(jn-im)*2+jir

              if (jn.le.isec2(2)) then
                zz = zfpdat(inm2)
              else
                zz = 0.
              endif

              if (icode.eq.NGRBVO) then
                SPVOR(ilevl,inm) = zz
              else if (icode.eq.NGRBD) then
                SPDIV(ilevl,inm) = zz
              else if (icode.eq.NGRBT) then
                SPT  (ilevl,inm) = zz
              else if (icode.eq.NGRBQ) then
                SPQ  (ilevl,inm) = zz
              else if (icode.eq.NGRBLNSP) then
                SPSP       (inm) = zz
              endif

            enddo
          enddo
        enddo

      endif
      END SUBROUTINE DECODE
      END SUBROUTINE READVEC
