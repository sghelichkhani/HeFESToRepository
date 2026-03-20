        subroutine open_rank_files(myrank)
c
c     Open output files with rank-specific names for MPI.
c     Called BEFORE setup/readin so that when readin opens
c     units 7, 31, 71 they go to rank-specific files.
c
        implicit none
        integer myrank, i, iu
        character*256 fname
        character*8 ustr
        integer, parameter :: nunits = 18
        integer units(nunits)
        data units/56,57,58,59,61,62,63,64,65,66,661,
     &           67,68,69,75,89,97,99/
c
c     Open fort.* units with rank suffix (these are never
c     opened by readin, so this sticks)
        do 10 i = 1, nunits
          iu = units(i)
          write(ustr, '(i0)') iu
          write(fname, '(a,a,a,i4.4)')
     &      'fort.', trim(ustr), '.', myrank
          open(iu, file=fname, status='unknown')
10      continue
c
        return
        end
c
        subroutine redirect_named_files(myrank)
c
c     Redirect units 7, 31, 71 to rank-specific files.
c     Called AFTER setup/readin, which opens these with
c     shared names (log, qout, landau).
c
        implicit none
        integer myrank
        character*256 fname
c
        close(7)
        close(31)
        close(71)
c
        write(fname, '(a,i4.4)') 'log.', myrank
        open(7, file=fname, status='unknown')
        write(fname, '(a,i4.4)') 'qout.', myrank
        open(31, file=fname, status='unknown')
        write(fname, '(a,i4.4)') 'landau.', myrank
        open(71, file=fname, status='unknown')
c
        return
        end
