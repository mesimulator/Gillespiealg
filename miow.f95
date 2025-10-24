!   PROGRAM FOR NUCLEOSOME SLIDING WITH MODIFICATION
!   NUCLEOSOME NUMBER IS 31 (90%)
!   TOTAL LATTICE SITE IS 5000 bp
    implicit none 
    integer *4 steps,runin,i,seed,j,nuc,k,k1,ii 
    integer *4 Nmax_site,event_select,event,key
    integer *4 nsp(1000),nfp(1000),gapr(1000),gapl(1000)
    integer *4 enzym(1000),cou_slide,cou_mody,cou_left,cou_right
    integer *4 nn2,nn1,itr,nrun,run,fileunit,nucmax,i1,i2
    integer *4 cou_forw,cou_back,cou_fall,counter 
    real *8 r1,r3,ran3,rsr(1000),rsl(1000),rate_sp,rate_sl,time(2000) 
    real *8 rate_for,rate_bac,rate_fall,rml(1000),rfall(1000),k_fall 
    real *8 stdev,sum2,tot_rate,k_slide,r2,k_jump,rmr(1000)
    real *8 lmax,lmin,p(1000),tau,rate_for1,sum,mtau(1000)   
!
!*********************INPUT-OUTPUT FILES*****************************
!
open(9,file='start.dat',form='formatted',access='sequential',status='unknown')
open(12,file='input.dat',form='formatted',access='sequential',status='unknown') 
open(51,file='output.dat',form='formatted',access='sequential',status='unknown') 
!
    k = 147           ! NUMBER OF BASE PAIRS
    nrun = 2          ! TOTAL NUMBER OF RUNS 
    nucmax = 31       ! MAXIMUM NUCLEOSOME NUMBER
    Nmax_site = 5000  ! MAXIMUM SITE INDEX
    k_slide = 0.0   ! SLIDING RATE OF A NUCLEOSOME
    k_jump = 1.00   ! ENZYME INTRODUCING RATE 
    k_fall = 0.01   ! FALL RATE OF ENZYME
!
    do i = 1,2000
    time(i) = 0.0    ! TIME
    enddo 	
!
    do i2 = 1,40  !  K_SLIDE LOOP 
    sum = 0.0 
    sum2 = 0.0 
    k_slide = k_slide + 0.2 ! 0.1

    do run = 1, nrun   ! MAIN LOOP
    
    do i = 1, nucmax
    read(9,*) nsp(i)   ! NUCLEOSOME POSITIONS
    !write(12,*) nsp(i)
    enddo

    do i = 1,nucmax
    enzym(i) = 0
    enddo

    do i = 1,2000
    time(i) = 0.0    ! TIME
    enddo
    !time = 0.0    ! TIME
    cou_slide = 0
    cou_mody = 0
    cou_left = 0
    cou_right = 0
    cou_forw = 0 
    cou_back = 0 
    cou_fall = 0 
    !
    seed = 12351 + run  ! 123
    !    
    do runin = 1, 62000 ! INNER LOOP  ! 62000
!
    tot_rate = 0.0  ! TOTAL RATE
    rate_sp = 0.0   ! TOTAL RATE
    rate_sl = 0.0   ! TOTAL RATE
    rate_for = 0.0  
    rate_bac = 0.0 
    rate_fall = 0.0 
    rate_for1 = 0.0 

	gapl(1) = nsp(1) - 1

	do i = 2,nucmax
 
	gapl(i) = nsp(i) - nsp(i-1) - k
	gapr(i-1) = gapl(i) 
    !write(13,*) gapl(i),gapr(i-1)
    enddo
    
	gapr(nucmax) = Nmax_site - nsp(nucmax) - k - 1
    !write(14,*) gapl(1),gapr(nucmax)
    
	do i = 1,nucmax          !*******SLIDING**********

    if(gapl(i).gt.10)then
    rsl(i) = k_slide
        else
		rsl(i) = 0.0
	endif
	
	if(gapr(i).gt.10)then 
		rsr(i) = k_slide
	else
		rsr(i) = 0.0
	endif
    
    rate_sl = rate_sl + rsr(i) + rsl(i)
	!write(25,*) 'tot_rate_slide=', rate_sl
    enddo 
!
!************FORWARD ENZYME RECRUITMENT***************    
!
    if((gapl(1).le.10).and.(enzym(1).eq.0))then 
    rmr(1) = k_jump
    else 
    rmr(1) = 0.0 
    endif 
    !write(52,*) rmr(1)
!    
    do i = 2,nucmax
    if((gapl(i).le.10).and.(enzym(i).eq.0).and.(enzym(i-1).eq.1))then
    rmr(i) = k_jump
    else
    rmr(i) = 0.0
    endif
    rate_for1 = rate_for1 + rmr(i)
    !write(24,*) 'tot_rate_forward=', rate_for1 
    enddo
    rate_for = rate_for1 + rmr(1) 
    !write(22,*) 'tot_rate_forward1=', rate_for
!
!************FALL OF AN ENZYME************** 
!
    do i = 1,nucmax
    if(enzym(i).eq.1)then
      rfall(i) = k_fall
    else
      rfall(i) = 0.0
    endif
    rate_fall = rate_fall + rfall(i)
    !write(27,*) 'tot_rate_fall=', rate_fall 
    enddo
!
!************BACKWARD ENZYME RECRUITMENT***************
!	
    do i = 1,nucmax-1
    if((gapr(i).le.10).and.(enzym(i).eq.0).and.(enzym(i+1).eq.1))then
    rml(i) = k_jump
    else
    rml(i) = 0.0
    endif
    rate_bac = rate_bac + rml(i)
    !write(26,*) 'tot_rate_backward=', rate_bac
    enddo
!
    tot_rate = rate_sl + rate_for + rate_fall + rate_bac 
    !write(20,*) 'tot_rate=', rate_sl, rate_for, rate_fall, rate_bac, tot_rate
!
    r2 = ran3(seed)
    tau = (1/tot_rate)*log(1/r2)  ! TIME STEP  
    time(run) = time(run) + tau        ! TIME UPDATE 
    !time = time + tau
    !write(48,*) 'time',time,tau 
!
    i = 0 
    do j = 1,nucmax 
    i = i + 1
    p(i) = rsl(j)
    !write(45,*) i, p(i)
    i = i + 1
    p(i) = rsr(j)
    !write(45,*) i, p(i)
    i1 = i
    i = i1
    enddo
    
    i = 62 
    do j = 1,nucmax
    i = i + 1
    if(rmr(j).ne.0.0)then 
    p(i) = rmr(j) 
    else 
    p(i) = 0 
    endif
    !write(72,*) i,p(i)
    enddo

    i = 93 
    do j = 1,nucmax
    i = i + 1
    if(rfall(j).ne.0.0)then 
    p(i) = rfall(j) 
    else 
    p(i) = 0 
    endif
    !write(73,*) i,p(i)
    enddo

    i = 124 
    do j = 1,nucmax-1
    i = i + 1
    if(rml(j).ne.0)then 
    p(i) = rml(j) 
    else 
    p(i) = 0 
    endif
    !write(71,*) i,p(i)
    enddo    
!
    r1 = ran3(seed)
    r3 = r1*tot_rate
    
    event = 1
    lmin = 0.0
    lmax = p(event)
    !write(75,*) r1,r2,r3

    key = 1
    do while (key.gt.0)
    if((r3.gt.lmin).and.(r3.lt.lmax))then
    !write(*,*) lmin,lmax,r1
    event_select = event
    !write(*,*) 'event_select', event_select
    key = -1
    else 
    event = event + 1
    lmin = lmax 
    lmax = lmax + p(event)
    !write(47,*) event,p(event)
    !
    !write(41,*) 'count',event
    endif
    enddo
!
!*******************CHOICE OF AN EVENT*****************************
!
    if(event_select.le.62)then         ! SLIDING
    cou_slide = cou_slide + 1
    !
    k1 = mod(event_select,2)
    !
    if(k1.eq.0)then                    ! SLIDE TO RIGHT
    cou_right = cou_right + 1
    !
    nuc = event_select/2
    nsp(nuc) = nsp(nuc) + 10
    !enzym(ii) = 0
    !write(*,*) 'nsp right',nsp(nuc) 
    elseif(k1.ne.0)then                ! SLIDE TO LEFT
    cou_left = cou_left + 1
    !
    nuc = event_select/2
    nuc = nuc + 1
    nsp(nuc) = nsp(nuc) - 10
    !enzym(ii) = 0
    !write(*,*) 'nsp left',nsp(nuc)
    endif
    
    elseif((event_select.gt.62).and.(event_select.le.93))then   ! FORWARD 
    cou_forw = cou_forw + 1
    nuc = event_select - 62
    enzym(nuc) = 1
    !
    elseif((event_select.gt.93).and.(event_select.le.124))then   ! FALLING 
    cou_fall = cou_fall + 1
    nuc = event_select - 93
    enzym(nuc) = 0
    !
    elseif((event_select.gt.124).and.(event_select.le.154))then   ! BACKWARD 
    cou_back = cou_back + 1
    nuc = event_select - 124
    enzym(nuc) = 1
    endif
    !
    do i = 1,nucmax 
    nsp(i) = nsp(i)
    !pp(i) = nsp(i) + k - 1
    !write(32,*) nsp(i)
    enddo
    !
    do i = 1,nucmax
    enzym(i) = enzym(i)
    enddo 
    !
    if(enzym(nucmax).eq.1)then   ! FIRST PASSAGE TIME
    counter = counter + 1
    write(*,*) 'steps =',counter
    go to 264
    endif
    !
    enddo ! runin INNER LOOP
    !
264 sum = sum + time(run) 
    write(55,*) time(run) 
    !
    rewind(9)
    rewind(12)
    enddo  ! MAIN LOOP ENDS ! run LOOP
    mtau(i2) = sum/nrun 
    write(66,*) k_slide, mtau(i2)   
    !
    enddo  ! rate LOOP	

    sum2 = 0.0 
    k_slide = 0.0 
    do i2 = 1, 40  
    k_slide = k_slide + 0.2 ! 0.1 
    do j = 1, 2    	
    sum2 = sum2 + (time(j) - mtau(i2))**2
    !
    write(57,*) sum2,mtau(i2) 
    enddo
    !   
    stdev = sqrt(sum2/nrun)
    write(56,*) k_slide, stdev, sum2	    
    rewind(56)
    rewind(57)  
    enddo 

    stop
    end 
!
!******THE FUNCTION TO GENERATE RANDOM NUMBERS******
!******FROM NUMERICAL RECEPIES/2ND EDITION**********
!
      FUNCTION ran3(seed)
      INTEGER seed
      INTEGER MBIG,MSEED,MZ
!     double precision MBIG,MSEED,MZ
      double precision ran3,FAC
      PARAMETER (MBIG=1000000000,MSEED=161803398,MZ=0,FAC=1d0/MBIG)
!     PARAMETER (MBIG=4000000.,MSEED=1618033.,MZ=0.,FAC=1./MBIG)
      INTEGER i,iff,ii,inext,inextp,k
      INTEGER mj,mk,ma(55)
!     double precision mj,mk,ma(55)
      SAVE iff,inext,inextp,ma
      DATA iff /0/
      if(seed.lt.0.or.iff.eq.0)then
        iff=1
        mj=MSEED-iabs(seed)
        mj=mod(mj,MBIG)
        ma(55)=mj
        mk=1
        do 11 i=1,54
          ii=mod(21*i,55)
          ma(ii)=mk
          mk=mj-mk
          if(mk.lt.MZ)mk=mk+MBIG
          mj=ma(ii)
11      continue
        do 13 k=1,4
          do 12 i=1,55
            ma(i)=ma(i)-ma(1+mod(i+30,55))
            if(ma(i).lt.MZ)ma(i)=ma(i)+MBIG
12        continue
13      continue
        inext=0
        inextp=31
        idum=1
      endif
      inext=inext+1
      if(inext.eq.56)inext=1
      inextp=inextp+1
      if(inextp.eq.56)inextp=1
      mj=ma(inext)-ma(inextp)
      if(mj.lt.MZ)mj=mj+MBIG
      ma(inext)=mj
      ran3=mj*FAC
      return
      END
