##############################
#Zoology800 Homework Week 13 #
##############################

# Author: Frank
# Data: Nov-25-2025


#*********************************************************
#Homework Week 13
#Submission instructions
#Submit a single URL to a public GitHub repository on Canvas.  Please make sure it works – i.e., that you can clone the repo as a project yourself.  Be sure to indicate in the submission who is in your group.  Submit a single URL for each group, but if you’re not the one submitting the URL, submit a comment mentioning the name of the person submitting for your group.

#*********************************************************

#*********************************************************
#Problem 

#To understand how maximum likelihood estimation of model parameters works, it helps to start with a simple problem and approach it using alternative methods.  In this case, we start with a simple linear regression: one continuous explanatory variable and one continuous response variable with normally distributed error.  We estimate the parameters of the linear regression model in three ways: using the analytical solution, ordinary least squares, and maximum likelihood.  The latter two we approach using a grid search and a more efficient optimization using the optim() function. 

#The data for all three come from randomly generated from a classmate’s Week 11 assignment.  The “ecological” scenario (we’re really stretching the ecology here) is:  

#Uther Pendragon is having some trouble with dragons in his medieval kingdom. They keep setting fire to the kingdom. He wants to hire a private contractor named Merlin (occupation: Wizard) to relocate the dragons, but private contractors are really expensive and Merlin can only capture half the dragons. The dragons are also all different sizes. To minimize the area burned by dragons, should Merlin focus on relocating small dragons, large dragons, or doesn’t it matter.  The data on dragon size and the area they burned should help answer this question. 

#***********************************************************

#***********************************************************
#Objective 1 
#A. Estimate the parameters of the linear regression of area burned on dragon size using the analytical solution to the linear regression (equation in lecture). 
#***********************************************************

library(ggplot2)
library(dplyr)
library(lubridate)

# read the data set
dragon <- read.csv("data/dragon_data.csv")
head(dragon)

#plot the data
ggplot(dragon, aes(x = size, y = acres_on_fire)) +
  geom_point(color = "blue", size = 3) +
  labs(
    x = "Dragon size",
    y = "Area burned",
    title = "Relationship between dragon size and acres_on_fire"
  ) +
  theme_minimal()


x <- dragon$size
y <- dragon$acres_on_fire
xm <- cbind(1, x)

dragonAS<-solve(t(xm)%*%xm) %*% (t(xm)%*%y)

dragonAS

dragonAS0 <- dragonAS[1]   # intercept
dragonAS1 <- dragonAS[2]

dragonAS0 
dragonAS1

ggplot(dragon, aes(x = size, y = acres_on_fire)) +
  geom_point(size = 3) +
  geom_abline(intercept = dragonAS0, slope = dragonAS1, color = "blue", size = 1.2) +
  labs(
    x = "Dragon size",
    y = "Acres_on_fire",
    title = "Linear regression using analytical solution"
  ) +
  theme_minimal()

#***********************************************************
#Objective 2 
#A. Estimate the parameters of the linear regression of area burned on dragon size using ordinary least squares based on: 
#a. A grid search (estimate the slope and intercept to the nearest 0.1) 
#b. Optimization using the optim() function 
#c. Verify that the optimization routine converged and is not sensitive to starting values
#***********************************************************

# Objective function (minimize RSS for a linear model)
min_RSS <- function(par, data) {  
  with(dragon, sum((par[1] + par[2] * x - y)^2))
}
# Initial parameter guess
initial_params <- c(0, 1)
# Run optim
dragonresult <- optim(par = initial_params, fn = min_RSS, data = dragon)

dragonresult0 <- dragonresult$par[1]  
dragonresult1 <- dragonresult$par[2]

ggplot(dragon, aes(x = size, y = acres_on_fire)) +
  geom_point(size = 3) +
  geom_abline(intercept = dragonresult0, slope = dragonresult1, color = "red", size = 1.2) +
  labs(
    x = "Dragon size",
    y = "Acres_on_fire",
    title = "Linear regression using Grid Search"
  ) +
  theme_minimal()


# Verify that the optimization routine converged and is not sensitive to starting values
initial_params_1 <- c(1, 11)
# Run optim
dragonresult1 <- optim(par = initial_params_1, fn = min_RSS, data = dragon)

initial_params_2 <- c(4, 9)
# Run optim
dragonresult2 <- optim(par = initial_params_2, fn = min_RSS, data = dragon)


results_compare <- data.frame(
  run = c("initial_0", "initial_1", "initial_2"),
  intercept = c(dragonresult$par[1], dragonresult1$par[1], dragonresult2$par[1]),
  slope     = c(dragonresult$par[2], dragonresult1$par[2], dragonresult2$par[2])
)

print(results_compare)


set.seed(123)
results_mutible <- replicate(20, {
  init <- runif(2, -20, 20)  # random start values.
  optim(par = init, fn = min_RSS, data = dragon)$par
}, simplify = "matrix")

results_mutible

#So the initial value will affect the value.


#test if these resluts successful convergence
dragonresult$convergence
dragonresult1$convergence
dragonresult2$convergence


#**********************************************************************
#Objective 3 
#A. Estimate the parameters of the linear regression of area burned on dragon size using maximum likelihood assuming that the residuals are normally distributed: 
#a. A grid search (estimate the slope and intercept to the nearest 0.1) 
#b. Optimization using the optim() function 
#c. Verify that the optimization routine converged and is not sensitive to starting values 
#**********************************************************************

neg_loglik <- function(par) {
  beta0 <- par[1]
  beta1 <- par[2]
  sigma <- par[3]
  
  # sigma need be >0
  if (sigma <= 0) return(Inf)
  n <- nrow(dragon)
  resid <- dragon$acres_on_fire - (beta0 + beta1*dragon$size)
  # MLH
  n/2*log(2*pi*sigma^2) + sum(resid^2)/(2*sigma^2)
}

#  A grid search (estimate the slope and intercept to the nearest 0.1) 
initial_params <- c(-1.4, 1.3, 10)  # beta0, beta1, sigma

result <- optim(
  par = initial_params,
  fn = neg_loglik,
  method = "L-BFGS-B",
  lower = c(-Inf, -Inf, 0.1),
  control = list(maxit = 1e5, factr = 1e-12)
)

result <- optim (par=initial_params, fn = neg_loglik, data = dragon)

beta0_MLH <- result$par[1]
beta1_MLH <- result$par[2]
sigma_MLH <- result$par[3]

beta0_MLH; beta1_MLH; sigma_MLH


#Another method

neg_loglik1 <- function(par,data) {
  beta0 <- par[1]
  beta1 <- par[2]
  sigma <- par[3]  
  
  
  mu <- beta0 + beta1 * data$size
 
   # sigma need be >0
  if (sigma <= 0) return(Inf)
  -sum (dnorm(data$acres_on_fire, mean = mu, sd = sigma, log = TRUE ))
}


result2<- optim (par=initial_params, fn =  neg_loglik1 , data = dragon, lower = c(-Inf, -Inf, 1e-6))

print(result2)

beta0_MLH2 <- result2$par[1]
beta1_MLH2 <- result2$par[2]
sigma_MLH2 <- result2$par[3]

beta0_MLH2; beta1_MLH2; sigma_MLH2


#**********************************************************************
#Objective 4 
#A. Compare the slope and intercept estimates from the three approaches.  Are they the same?  (They should be very close) 
#**********************************************************************

#Yes, All these  approaches have very similar result. 