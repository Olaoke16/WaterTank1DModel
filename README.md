This repository contains a one-dimensional thermal model of a water storage tank during the soak period. 
The model is developed along the vertical (z)-axis and solved using the Finite Difference Method (FDM). 
The main objective is to simulate the transient temperature distribution in the tank when there is no water draw, allowing the tank to evolve mainly under thermal diffusion, heat loss, and vertical stratification effects.
Water storage tanks often exhibit temperature stratification, where hotter water remains near the top of the tank while cooler water stays near the bottom. 
During the soak period, there is no inlet or outlet flow, so the temperature field changes mainly due to conduction, heat loss through the tank wall, and internal thermal redistribution.
This project provides a simple numerical framework for studying this behavior using a 1D finite difference formulation. 
The tank height is divided into discrete nodes along the vertical direction, and the energy equation is solved over time to predict the temperature profile.
One-dimensional water tank model along the vertical (z)-axis
Finite Difference Method implementation
Transient soak-period simulation
Temperature distribution prediction with time
Ability to observe vertical thermal stratification
Simple structure for future extension to draw and recovery periods
Attached are the temperature contours and axial sensor readings at three locations


<img width="689" height="304" alt="image" src="https://github.com/user-attachments/assets/1a3e998f-6dac-4b53-b9dd-32481491fc29" />
<img width="746" height="304" alt="image" src="https://github.com/user-attachments/assets/91e07b4b-fa6e-4357-ac44-27571d0c7784" />
<img width="758" height="630" alt="image" src="https://github.com/user-attachments/assets/ee01e9ff-d518-4bfa-a61e-0e2aa392e956" />
<img width="766" height="630" alt="image" src="https://github.com/user-attachments/assets/1582b052-1610-4ae1-bbe8-666ad098ef8d" />
