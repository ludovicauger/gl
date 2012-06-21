      subroutine subidir(kproca,kmyseta,ldoutp,kulout,kmysenda,kmyrecva)

!**** *SUBIDIR * - Calculate bi-directional communication tables

!     Purpose.
!     --------
!           Initialize mysenda and mysendb in yommp in case bi-directional
!           transposition is applied.

!**   Interface.
!     ----------
!        *CALL* *SUBIDIR *

!        Explicit arguments :  kproca   - number of PEs in A-direction (input)
!        --------------------  kmyseta  - A-set number for this PE (input)
!                              ldoutp   - diagnostic output switch (input)
!                              kulout   - diagnostic output unit (input)
!                              kmysenda - communication table for sends
!                              kmyrecva - communication table for recvs

!        Implicit arguments :
!        --------------------


!     Method.
!     -------
!        See documentation

!     Externals.   NONE.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        MPP Group *ECMWF*

!     Modifications.
!     --------------
!        Original : 95-10-01
!     ------------------------------------------------------------------
      implicit logical (l)

      integer kmysenda(kproca-1), kmyrecva(kproca-1)
      integer imatrx(kproca,kproca), icnt(kproca), ictabl(kproca,kproca)

!      -----------------------------------------------------------------

!*       1.    Initialize help arrays
!              ----------------------

      do j1=1,kproca
        do j2=1,kproca
          imatrx(j1,j2)=0
        enddo
      enddo

      do j=1,kproca
        icnt(j)=0
      enddo

! fill upper left diagonal

      do j1=1,kproca
        iset=j1-1
        do j2=1,kproca
          if(j1.ne.j2) then
            imatrx(j1,j2)=mod(iset,kproca-1)+1
            iset=iset+1
          endif
        enddo
      enddo

!  make matrix symmetric 

      do j1=1,kproca
        do j2=j1,kproca
          imatrx(j2,j1)=imatrx(j1,j2)
        enddo
      enddo

      do jx=1,kproca
        iset=0
        do j1=1,kproca
          do j=1,kproca
            icnt(j)=0
          enddo
          do j2=1,kproca
            if(imatrx(j1,j2).ne.0)then
              icnt(imatrx(j1,j2))=icnt(imatrx(j1,j2))+1
            endif
          enddo

          idup=-1
          imiss=-1
          do j=1,kproca-1
            if(icnt(j).gt.1) then
              idup=j
            endif
            if(icnt(j).lt.1) then
              imiss=j
            endif
          enddo

          ichg=0
          if(idup.gt.0) then
            do j2=1,kproca
              if(imatrx(j1,j2).eq.idup) then
                ichg=j2
              endif
            enddo
            if(iset.eq.0) then
              if(ichg.gt.0) then
                i=ichg
                imatrx(j1,i)=imiss
                imatrx(i,j1)=imatrx(j1,i)
                iset=1
              endif
            endif
          endif
        enddo
      enddo

!   Check for consistency

      ierr=0
      do j1=1,kproca
        do j2=1,kproca
          if(imatrx(j1,j2).ne.imatrx(j2,j1)) then
            if (ldoutp) write(kulout,*) ' subidir: ERROR ',j1,j2,
     &      ' matrix entry not symmetric'
            ierr=1
          endif
        enddo
      enddo

      do j1=1,kproca
        do j=1,kproca
          icnt(j)=0
        enddo
        do j2=1,kproca
          if(imatrx(j1,j2).ne.0) then
            icnt(imatrx(j1,j2))=icnt(imatrx(j1,j2))+1
          endif
        enddo
        do j2=1,kproca-1
          if(j1.ne.j2) then
            if(icnt(j2).ne.1) then
              write(kulout,*) ' subidir: ERROR dup ',j1,j2
              ierr=2
            endif
          endif
        enddo
      enddo

      if(ierr.ne.0) then
        write(kulout,*) ' subidir: fatal error in matrix ',ierr,kproca
        call abor1('subidir: ERROR - program stopped'  )
      endif

      do j=1,kproca-1
        do j1=1,kproca
          do j2=j1,kproca
            if(imatrx(j1,j2).eq.j) then
              ictabl(j1,j)=j2
              ictabl(j2,j)=j1
            endif
          enddo
        enddo
      enddo

      do j=1,kproca-1
        isend=ictabl(kmyseta,j)
        if(ictabl(isend,j).ne.kmyseta.and.ldoutp) then
          if (ldoutp) write(kulout,*) ' subidir problem ',kmyseta,
     &        ictabl(kmyseta,j),ictabl(isend,j)
        endif
      enddo

      do j=1,kproca-1
        kmysenda(j)=ictabl(kmyseta,j)
        kmyrecva(j)=ictabl(kmyseta,j)
      enddo

      return
      end


