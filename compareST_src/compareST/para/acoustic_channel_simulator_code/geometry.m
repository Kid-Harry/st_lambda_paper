%% Plot the nominal channel geometry: 
h0=200; % surface height (depth) [m]
ht0=150; % TX height [m]
hr0=100; % RX height [m]
d0=1000; % channel distance [m]

figure; 
plot([0,0], [0,ht0], 'r'), hold on,
plot(0,ht0, 'rx', 'linewidth', 2, 'markersize', 10), 
plot([d0,d0], [0,hr0], 'r'), 
plot(d0,hr0, 'rx', 'linewidth', 2, 'markersize', 10),
plot([-.1*d0, 1.1*d0], [0, 0], 'k', 'linewidth', 2),
plot([-.1*d0, 1.1*d0], [h0,h0], 'b', 'linewidth', 2),

axis([-.1*d0, 1.1*d0, -.1*h0, 1.1*h0]),
xlabel('range [m]'), ylabel('height above bottom [m]'),
text(.02*d0, ht0, 'TX'), text(1.02*d0, hr0, 'RX'), 
title('Nominal channel geometry')