        FUNCTION obeam_check(sigma)
c       three possible outputs:
c       0  if some measurements from all beams
c       50 if either inner beam missing
c       99 if fore and aft outer beams missing

        real  sigma(1,4)
        real  DEFAULT
        integer obeam_check

        DEFAULT = 1.7E38

        ns01=0
        ns02=0
        ns03=0
        ns04=0
        do ibeam = 1,4
           do isbea = 1,1
              if(sigma(isbea,ibeam) > 1.E36) cycle

              if(ibeam==1) then
           	ns01=ns01+1
              elseif(ibeam==2) then
           	ns02=ns02+1
              elseif(ibeam==3) then
           	ns03=ns03+1
              elseif(ibeam==4) then
           	ns04=ns04+1
              endif

           enddo
        enddo

!        WRITE(*,*) 'ns01 ns02 ns03 ns04=',ns01,ns02,ns03,ns04


        if(ns02 < 1 .or. ns04 < 1) then
!          WRITE(*,*) 'Not enought sigma0s for retrieval'
          obeam_check = 99
          goto 80
        endif

        if(ns01 < 1 .or. ns03 < 1) then
          obeam_check = 50
          goto 80
        endif

        obeam_check = 0

  80    return
        end
