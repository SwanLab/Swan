clc,clear,close all
b = 1.0;
dmax_values = linspace(0,1,11);

%%AT1
omega = @(d) d;
g = @(d) (1-d).^2;

%%Wu
omega = @(d) 2.*d - d.^2;
g = @(d) (1-d).^2 ./ ((1-d).^2 + d);

S = @(d) 1./g(d);
plot_damage_profiles(omega, S, dmax_values, b)


function plot_damage_profiles(omega, S, dmax_values, b)

    figure;
    hold on;

    %% Blue-to-red colormap
    n = 256;
    blue = [0 0 1];
    red  = [1 0 0];

    cmap = [linspace(blue(1),red(1),n)', ...
            linspace(blue(2),red(2),n)', ...
            linspace(blue(3),red(3),n)'];

    % Assign colour according to maximum damage
    if max(dmax_values) > min(dmax_values)
        colors = interp1( ...
            linspace(min(dmax_values),max(dmax_values),n), ...
            cmap, dmax_values);
    else
        colors = repmat(blue,length(dmax_values),1);
    end

    %% Calculate and plot profiles
    for k = 1:length(dmax_values)

        dmax = dmax_values(k);

        if dmax == 0
            x_values = linspace(-2*b,2*b,100);
            d_values = zeros(size(x_values));
        else

            Psi = @(d) omega(d) - ...
                omega(dmax).*(S(d)-S(0))./(S(dmax)-S(0));

            F = @(d) integral(@(t) ...
                2*(dmax-d).*t ./ sqrt( ...
                Psi(d+(dmax-d).*t.^2)), ...
                0,1,'RelTol',1e-8,'AbsTol',1e-10);

            d_half = linspace(1e-5,dmax-1e-5,500);
            x_half = zeros(size(d_half));

            for i = 1:length(d_half)
                x_half(i) = b*F(d_half(i));
            end

            d_half = [dmax,d_half];
            x_half = [0,x_half];

            [x_half,idx] = sort(x_half);
            d_half = d_half(idx);

            x_values = [-fliplr(x_half(2:end)),x_half];
            d_values = [fliplr(d_half(2:end)),d_half];
        end

        plot(x_values/b,d_values, ...
            'Color',colors(k,:), ...
            'LineWidth',2, ...
            'DisplayName',sprintf('$d_{max}=%.2f$',dmax));

    end

    %% Plot formatting
    colormap(cmap);
    clim([min(dmax_values),max(dmax_values)]);

    cb = colorbar;
    cb.Label.String = '$d_{\max}$';
    cb.Label.Interpreter = 'latex';

    xlabel('$x/b$','Interpreter','latex');
    ylabel('$d(x)$','Interpreter','latex');

    %legend('Interpreter','latex','Location','best');
    title('Rational damage profile evolution')
    grid on;
    box on;
    hold off;

end
