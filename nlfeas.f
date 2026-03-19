            subroutine nlfeas(x,nnew,ndim,minf,icase,itry)
	include 'P1'
	include 'numpar.inc'
	include 'chem.inc'
	include 'absent.inc'

	integer ndim,icase,i,ic,j,jconstr,jspec,nconstr,need_gradient,iph,ispec,lph,jph,kph,itry
	integer nfail_null,neligible
	integer nc_save,ncs_save,nnull_save,nnulls_save
	double precision grad,val,vsum
	double precision s_save(ncompp,nspecp),b_save(ncompp)
	double precision n1_save(nspecp),n_save(nspecp)
	double precision q1_save(nspecp,nspecp),q2_save(nspecp,nspecp)
	logical absents_save(nspecp),absent_save(nphasep)
            external myfeas, myconfeas
             double precision da(nspecp,nspecp)
             double precision x(nspecp), minf
	     double precision nnew(nspecp)
	     logical valid,validc
             integer ires
             integer*8 opt
             include 'nlopt.f'
	     integer, parameter :: itmax = 100
	double precision, parameter :: ftol=1.e-5, xtol=1.e-5
        logical spinod(nspecp),spinph(nphasep)
        common /spinc/ spinod,spinph
	write(31,*) 'in nlfeas'
c	write(31,*) ndim,(nnew(i),i=1,ndim)

	if (nnull .le. 0) then
	 write(31,*) 'WARNING: nlfeas skipped, nnull=',nnull
	 icase = -1
	 return
	end if
	if (nnull .gt. 0) then
     	 call nlfeasopt(x,nnew,ndim,minf,icase,itry,ires)
C  If nlfeasopt is successful write out and return
 	 if (icase .eq. 0 .and. ires .ge. 0) go to 20
C  If nlfeasopt is not successful then
C  if itry eq 0 write out and return
C  if itry ne 0 remove all phases and then add phases back one at a time until a feasible solution is found.
	 if (itry .eq. 0) go to 20
	 go to 10
	end if
	return
10	continue

C  Save global state before combinatorial search
	do 41 j=1,nspec
	 n1_save(j) = n1(j)
	 n_save(j) = n(j)
	 absents_save(j) = absents(j)
	 do 41 i=1,nspec
	  q1_save(j,i) = q1(j,i)
	  q2_save(j,i) = q2(j,i)
41	continue
	do 42 j=1,nspec
	 do 42 i=1,nco
	  s_save(i,j) = s(i,j)
42	continue
	do 43 i=1,nco
	 b_save(i) = b(i)
43	continue
	do 44 i=1,nph
	 absent_save(i) = absent(i)
44	continue
	nc_save = nc
	ncs_save = ncs
	nnull_save = nnull
	nnulls_save = nnulls

c        call nlo_destroy(opt)
	nfail_null = 0
	neligible = 0
	do 12 iph=1,nph
	 do 11 lph=1,nph
11	 absent(lph) = .true.
	 if (spinph(iph)) go to 12
	 neligible = neligible + 1
	 absent(iph) = .false.
	 write(31,*) 'Try nlfeas with phase present',iph
         do 14 ispec=1,nspec
	  absents(ispec) = .true.
          if (f(iph,ispec) .ne. 0 .and. .not. spinod(ispec)) absents(ispec) = .false.
14       continue
         call sform(s,b,n1,q1,q2,nspec,nco,nc,ncs,nnull,nnulls,absents)
	 if (nnull .lt. 0) then
	  nfail_null = nfail_null + 1
	  go to 12
	 end if
	 if (nnull .ne. nnulls) then
	  nfail_null = nfail_null + 1
	  go to 12
	 end if
     	 call nlfeasopt(x,nnew,ndim,minf,icase,itry,ires)
	 if (icase .ne. 0) go to 12
	 if (ires .lt. 0) go to 12
	 go to 20
12	continue
	if (neligible .gt. 0 .and. nfail_null .ge. neligible) then
	 write(31,*) 'WARNING: all single-phase attempts rank-deficient'
     &    ,' skipping pairs and triplets'
	 go to 50
	end if
	do 22 iph=1,nph-1
	 do 22 jph=iph+1,nph
	  do 21 lph=1,nph
21	  absent(lph) = .true.
	  if (spinph(iph) .or. spinph(jph)) go to 22
	  absent(iph) = .false.
	  absent(jph) = .false.
	  write(31,*) 'Try nlfeas with phases present',iph,jph
          do 24 ispec=1,nspec
	   absents(ispec) = .true.
           if (f(iph,ispec) .ne. 0 .and. .not. spinod(ispec)) absents(ispec) = .false.
           if (f(jph,ispec) .ne. 0 .and. .not. spinod(ispec)) absents(ispec) = .false.
24        continue
          call sform(s,b,n1,q1,q2,nspec,nco,nc,ncs,nnull,nnulls,absents)
	  if (nnull .lt. 0) go to 22
	  if (nnull .ne. nnulls) go to 22
     	  call nlfeasopt(x,nnew,ndim,minf,icase,itry,ires)
	  if (icase .ne. 0) go to 22
	  if (ires .lt. 0) go to 22
	  go to 20
22	continue
	do 32 iph=1,nph-2
	 do 32 jph=iph+1,nph-1
	  do 32 kph=jph+1,nph
	   do 31 lph=1,nph
31	   absent(lph) = .true.
	   if (spinph(iph) .or. spinph(jph) .or. spinph(kph)) go to 32
	   absent(iph) = .false.
	   absent(jph) = .false.
	   absent(kph) = .false.
	   write(31,*) 'Try nlfeas with phases present',iph,jph,kph
           do 34 ispec=1,nspec
	    absents(ispec) = .true.
            if (f(iph,ispec) .ne. 0 .and. .not. spinod(ispec)) absents(ispec) = .false.
            if (f(jph,ispec) .ne. 0 .and. .not. spinod(ispec)) absents(ispec) = .false.
            if (f(kph,ispec) .ne. 0 .and. .not. spinod(ispec)) absents(ispec) = .false.
34         continue
           call sform(s,b,n1,q1,q2,nspec,nco,nc,ncs,nnull,nnulls,absents)
	   if (nnull .lt. 0) go to 32
	   if (nnull .ne. nnulls) go to 32
     	   call nlfeasopt(x,nnew,ndim,minf,icase,itry,ires)
	   if (icase .ne. 0) go to 32
	   if (ires .lt. 0) go to 32
	   go to 20
32	continue

C  Combinatorial search exhausted without finding feasible solution
C  Restore global state to what it was before the search
50	continue
	do 51 j=1,nspec
	 n1(j) = n1_save(j)
	 n(j) = n_save(j)
	 absents(j) = absents_save(j)
	 do 51 i=1,nspec
	  q1(j,i) = q1_save(j,i)
	  q2(j,i) = q2_save(j,i)
51	continue
	do 52 j=1,nspec
	 do 52 i=1,nco
	  s(i,j) = s_save(i,j)
52	continue
	do 53 i=1,nco
	 b(i) = b_save(i)
53	continue
	do 54 i=1,nph
	 absent(i) = absent_save(i)
54	continue
	nc = nc_save
	ncs = ncs_save
	nnull = nnull_save
	nnulls = nnulls_save
	icase = -1
	write(31,*) 'nlfeas: combinatorial search failed, state restored'
	return

20	continue

        write(31,*) 'Leaving nlfeas with n-vector:',minf,ires
        write(31,'(71f9.5)') (n(i),i=1,nspec)

	call newfrm(q2,n,n1,nnew,nspec,nnull,absents)
     
c             call nlo_destroy(opt)
     
	return
     	end
