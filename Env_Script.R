
############################# BIENVENUE #############################

############# I SOLEMNLY SWEAR THAT I AM UP TO NO GOOD ##############

## Loading package

library(metafor)

## Retrieving data

url <- "https://raw.githubusercontent.com/KimmoSorjonen/26.01_Env/main/dfall.csv"

dfall <- read.csv(url, header = TRUE)

dfx <- dfall[,1:4] ## Pro-environmental behaviors
dfy <- dfall[,5:8] ## Affective well-being

#############
## Function for estimating the three effects (a1, b1, c1)
## between person-mean-centered scores.
## Takes two dataframes as input

PmcEffFun <- function(dfx,dfy){
  
  persmean.x <- rowMeans(dfx,na.rm=T) ## personal means on X
  persmean.y <- rowMeans(dfy,na.rm=T) ## personal means on Y
  
  pmc.x <- dfx - persmean.x ## centered X
  pmc.y <- dfy - persmean.y ## centered Y
  
  numvar <- ncol(pmc.x) ## number of waves
  
  diff.x <- pmc.x[,2:numvar] - pmc.x[,1:(numvar-1)] ## difference scores X
  diff.y <- pmc.y[,2:numvar] - pmc.y[,1:(numvar-1)] ## difference scores Y
  
  numrun <- ncol(diff.x) ## number of difference scores
  
  bx <- sex <- lowx <- uppx <- by <- ## empty vectors, filled below
    sey <- lowy <- uppy <- vector()
  
  for(i in 1:numrun){ ## looping through difference scores
    
    fit1.x <- lm(diff.y[,i] ~ pmc.x[,i] + pmc.y[,i]) ## Eq. 1, X on Y
    fit2.x <- lm(diff.y[,i] ~ pmc.x[,i] + pmc.y[,(i+1)]) ## Eq. 2, X on Y
    fit3.x <- lm(diff.y[,i] ~ pmc.x[,i]) ## Eq. 3, X on Y
    
    fit1.y <- lm(diff.x[,i] ~ pmc.y[,i] + pmc.x[,i]) ## Eq. 1, Y on X
    fit2.y <- lm(diff.x[,i] ~ pmc.y[,i] + pmc.x[,(i+1)]) ## Eq. 2, Y on X
    fit3.y <- lm(diff.x[,i] ~ pmc.y[,i]) ## Eq. 3, Y on X
    
    b1.x <- fit1.x$coefficients[2] ## a1, X on Y
    b2.x <- fit2.x$coefficients[2] ## b1, X on Y
    b3.x <- fit3.x$coefficients[2] ## c1, X on Y
    
    b1.y <- fit1.y$coefficients[2] ## a1, Y on X
    b2.y <- fit2.y$coefficients[2] ## b1, Y on X
    b3.y <- fit3.y$coefficients[2] ## c1, Y on X
    
    se1.x <- summary(fit1.x)$coefficients[2,2] ## standard errors
    se2.x <- summary(fit2.x)$coefficients[2,2]
    se3.x <- summary(fit3.x)$coefficients[2,2]
    
    se1.y <- summary(fit1.y)$coefficients[2,2]
    se2.y <- summary(fit2.y)$coefficients[2,2]
    se3.y <- summary(fit3.y)$coefficients[2,2]
    
    low1.x <- confint(fit1.x)[2,1] ## lower CI
    low2.x <- confint(fit2.x)[2,1]
    low3.x <- confint(fit3.x)[2,1]
    
    low1.y <- confint(fit1.y)[2,1]
    low2.y <- confint(fit2.y)[2,1]
    low3.y <- confint(fit3.y)[2,1]
    
    upp1.x <- confint(fit1.x)[2,2] ## upper CI
    upp2.x <- confint(fit2.x)[2,2]
    upp3.x <- confint(fit3.x)[2,2]
    
    upp1.y <- confint(fit1.y)[2,2]
    upp2.y <- confint(fit2.y)[2,2]
    upp3.y <- confint(fit3.y)[2,2]

    bv.x <- c(b1.x,b2.x,b3.x) ## vectors of values
    bv.y <- c(b1.y,b2.y,b3.y)
    
    sev.x <- c(se1.x,se2.x,se3.x)
    sev.y <- c(se1.y,se2.y,se3.y)
    
    lowv.x <- c(low1.x,low2.x,low3.x)
    lowv.y <- c(low1.y,low2.y,low3.y)
    
    uppv.x <- c(upp1.x,upp2.x,upp3.x)
    uppv.y <- c(upp1.y,upp2.y,upp3.y)
    
    bx <- c(bx,bv.x) ## adding values to vectors
    by <- c(by,bv.y)
    
    sex <- c(sex,sev.x)
    sey <- c(sey,sev.y)
    
    lowx <- c(lowx,lowv.x)
    lowy <- c(lowy,lowv.y)
    
    uppx <- c(uppx,uppv.x)
    uppy <- c(uppy,uppv.y)
  }
  
  ## vectors to a data frame
  
  dfres <- data.frame(bx=bx,sex=sex,lowx=lowx,uppx=uppx,
                      by=by,sey=sey,lowy=lowy,uppy=uppy)
  
  return(dfres) ## the function returns the data frame
}


restab <- PmcEffFun(dfx=dfx,dfy=dfy) ## employing function on the data
restab ## lets have a look


#############
## Meta-analyses

## Following Bartos et al.

we <- 1/nrow(restab) ## weighting the effects equally

ran.x <- rma(yi=restab$bx, vi=restab$sex^2)
res.x <- rma(yi=restab$bx, vi=(restab$sex^2)/we, tau=ran.x$tau2)

ran.y <- rma(yi=restab$by, vi=restab$sey^2)
res.y <- rma(yi=restab$by, vi=(restab$sey^2)/we, tau=ran.y$tau2)

## The effects

metb.x <- as.numeric(res.x$b); metlow.x <- res.x$ci.lb; metupp.x <- res.x$ci.ub
metb.y <- as.numeric(res.y$b); metlow.y <- res.y$ci.lb; metupp.y <- res.y$ci.ub


#############
## Figure

panlab <- c("A: PEB → AWB", 
            "B: AWB → PEB") ## labels on top

slab <- c("10.RMA","", ## y-labels
          "9.c1.3","8.b1.3","7.a1.3",
          "6.c1.2","5.b1.2","4.a1.2",
          "3.c1.1","2.b1.1","1.a1.1")

cx <- 0.8 ## sizing factor

if(dev.cur()==2) dev.off() ## removing earlier plots
par(mar=c(1,1,0,0), oma=c(1.5,3,1.4,1.4), mfrow=c(1,2)) ## setting margins and layout

for(i in 1:2){ ## in both directions
  
  if(i==1){ ## for panel A
    
    bv <- restab$bx ## point estimates
    lowv <- restab$lowx ## lower CI
    uppv <- restab$uppx ## upper CI
    metb <- metb.x ## meta-analytic effect
    metlow <- metlow.x ## lower CI
    metupp <- metupp.x ## upper CI
    
    r.low <- -0.6 ## range, lower
    r.upp <- 0.1 ## range, upper
  }
  
  if(i==2){
    
    bv <- restab$by ## see above
    lowv <- restab$lowy
    uppv <- restab$uppy
    metb <- metb.y
    metlow <- metlow.y
    metupp <- metupp.y
    
    r.low <- -0.6 ## range, lower
    r.upp <- 0.1 ## range, upper
  }
  
  f.upp <- r.upp+1.9*(r.upp-r.low) ## room for text
  
  numeff <- nrow(restab)+2 ## number of rows per panel (one is empty)
  
  plot(c(r.low,f.upp),c(0.5,(numeff+0.5)), type="n",xaxt="n",yaxt="n",xlab="",ylab="") ## empty plot
  axis(1,at=0,labels=0, cex.axis=cx) ## x-axis
  axis(2,at=1:numeff,labels=F, las=1, cex.axis=cx) ## y-tics
  if(i==1) axis(2,at=1:numeff,labels=slab, las=1, cex.axis=cx) ## y-labels
  
  mtext(panlab[i],3, line=0.2, cex=cx) ## label on top
  
  lines(c(0,0),c(-1,100),col="gray") ## vertical gray line at x=0
  
  yval <- numeff ## y-placement
  
  for(j in 1:nrow(restab)){ ## for the effects
    
    tx <- paste(round(bv[j],2)," [", round(lowv[j],2),"; ", 
                round(uppv[j],2),"]", sep="") ## string with values
    
    lines(c(-2,r.upp),c(yval,yval), col="gray") ## vertical gray line
    arrows(lowv[j],yval,uppv[j],yval,angle=90,code=3,length=0.05,lwd=2) ## CI
    points(bv[j],yval,pch=21,col="black",bg="black") ## point for effect
    text(r.upp,yval,tx,pos=4,cex=cx) ## adding string with values
    
    yval <- yval-1 ## next row, please
  }
  
  lines(c(-2,5),c(2,2),lty=2) ## dashed line
  lines(c(-2,r.upp),c(1,1),col="gray") ## gray vertical line
  
  polygon(c(metlow,metb,metupp,metb), c(1,1.5,1,0.5), ## diamond for RMA 
          col = "black", border = "black", lwd = 1)
  
  tx.ma <- paste(round(metb,2)," [", round(metlow,2),"; ", round(metupp,2),"]", sep="") ## string with values
  text(r.upp,1,tx.ma,pos=4,cex=cx) ## adding string of values
}

########################## MISCHIEF MANAGED #########################

############################# AU REVOIR #############################


