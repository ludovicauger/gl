c
c     The necessary condition for "myproc" being a "round-robin" owner
c     process for a virtual process "pe":
c
c     if (mod(pe-1,nproc) + 1 == myproc) then ...
c
c        or a short hand notation
c
c     if (physproc(pe) == myproc) then 
c
c     The use requires nproc i.e. at least "USE yomparallel, only : nproc"
c

      integer physproc, pe
      physproc(pe) = mod(pe-1,nproc) + 1
