import matplotlib.pyplot as plt 
from matplotlib import cm
from matplotlib.colors import ListedColormap
import numpy as np

import scipy.stats as stats
from utils.general import flatten

# --------
# All plotting associated functions
# --------

_colors = ['#9ECAE1', '#2171B5', '#08306B','#DAB2DB', '#E9B198', '#94D9C5' ]
plot_settings = {'font.family':'sans-serif', 'font.sans-serif': 'Helvetica','axes.linewidth': 0.8}

# -----
# general
# -----

# colormap maker
def change_colormap(loc = 128, changeend = True, color = [248/256, 24/256, 148/256, 1], originalcmap = 'viridis'): 
    """Funcntion to change a given colormap"""
    cmap_original = cm.get_cmap(originalcmap, 256)
    newcolors = cmap_original(np.linspace(0, 1, 256))

    color = np.array(color)
    if changeend: 
        newcolors[loc:, :] = color
    else: 
        newcolors[:loc, :] = color
    newcmap = ListedColormap(newcolors)
    return newcmap

def hex_to_rgb(value):
    value = value.lstrip('#')
    lv = len(value)
    tmp = tuple(int(value[i:i + lv // 3], 16) for i in range(0, lv, lv // 3))
    col = list()
    for i in tmp: 
        col.append(i/255)
    # col.append(1)
    return col

# -----
# HISTOGRAMMS
# -----
 
def hist_background_with_highlight(background,  
        highlights = [], 
        xlabel = '', 
        ylabel = 'density',
        colors = [_colors[1], _colors[5]],
        title = '', 
        annot = None, 
        save = False, 
        fname = None):
    """Shall plot a histogramm with highlighted values (vertical lines)
    Input: 
    background: list of values
    highlights:  dict for additional annotations {annotation : value }
    """

    figure, ax = plt.subplots(figsize = (17, 7)) 
    n, x, _  = plt.hist(background, bins = np.max([int(len(background)/3), 1]), color = colors[0], alpha = 0.5, density = True)
    density = stats.gaussian_kde(background)    
    plt.plot(x, density(x), color = colors[3])
    if highlights: 
        for text, h in highlights.items():
            plt.vlines(h, max(n)*0.85, 0,  color = colors[1], linewidth = 4)
            plt.text(h, max(n)*0.90 , text, fontsize= 13, rotation = 'vertical')
        # plt.legend(['selected'])
    ax.spines['right'].set_visible(False)
    ax.spines['top'].set_visible(False)
    plt.xlabel(xlabel)
    plt.ylabel(ylabel)
    plt.title (title)
    if save: 
        figure.savefig(str(fname + '.pdf'), bbox_inches = "tight")
    return figure

@plt.rc_context({'font.family':'sans-serif', 'font.sans-serif': 'Helvetica','axes.linewidth': 0.8}) 
def basic_histogram(values, 
        title = 'basic_histogram',
        ylabel = '', 
        xlabel = '', 
        size = (12,7),
        bins = None, 
        color = _colors[1], 
        save = False,
        fname = 'basic_histogram'): 

    if bins == None: 
        if len(values) < 50: 
            bins = int(len(values))
        else: 
            bins = 50
    figure, ax = plt.subplots(figsize = size) 
    plt.hist(values, bins = bins, color = color)
    plt.xlabel(xlabel)
    plt.ylabel(ylabel)
    plt.title(title)
    ax.spines['right'].set_visible(False)
    ax.spines['top'].set_visible(False)

    # ax.spines['left'].set_bounds((lower_bound, upper_bound))
    my_range = range(0, max(values))
    ax.spines['bottom'].set_bounds((0, len(my_range)))

    ax.spines['left'].set_position(('outward', -20))
    ax.spines['bottom'].set_position(('outward', 8))

    
    if save: 
        print ('saving to %s' %str(fname + '.pdf'))
        plt.savefig(str(fname + '.pdf'), bbox_inches='tight')
    plt.show()



# -----
# BARPLOTS
# ------
def horizontal_barchart_series(series, **kwargs):
    """Makes a horizontal barchart from a list of series
    Input: 
    series: list of series to plot, the first series will be sorted and its sorting used for the others
    kwargs: see horizontal barchart"""
    series[0] = series[0].sort_values()
    for i, serie in enumerate(series[1:]):
        serie = serie.reindex(list(series[0].index))
        series[i+1] = serie
    horizontal_barchart(series[0].index, series, **kwargs)

def vertical_barchart_series(series, **kwargs):
    """Makes a horizontal barchart from a list of series
    Input: 
    series: list of series to plot, the first series will be sorted and its sorting used for the others
    kwargs: see horizontal barchart"""
    series[0] = series[0].sort_values(ascending = False)
    for i, serie in enumerate(series[1:]):
        serie = serie.reindex(list(series[0].index))
        series[i+1] = serie
    vertical_barchart(series[0].index, series, **kwargs)

@plt.rc_context({'font.family':'sans-serif', 'font.sans-serif': 'Helvetica','axes.linewidth': 0.8}) 
def vertical_barchart(labels, 
                        values, 
                        title = '', 
                        ylabel = '', 
                        xlabel = '',
                        figsize = None, # if non fisgize is set automatically depending on the number of values
                        ylim = (None,None), 
                        legend = None, 
                        alpha_line = 0.6, 
                        alpha_dot = 1, 
                        bar_width = 5, 
                        threshold_line = None, # set to float to get a horizontal threshold line
                        threshold_color = 'k',
                        colors = [_colors[2],_colors[0],_colors[1]] ,
                        dots = True, # turn on and off the dots
                        lines = True, # set lines to 'one' to have only one thin black line instead of the colored ones
                        save = False, 
                        fname = ''):
    
    if not figsize: 
        figsize = (np.min([len(labels)/4, 17]), 10)
    
    my_range=list(range(1,len(labels)+1))
    if ylim[0] != None: 
        lower_bound = ylim[0]
    else: 
        lower_bound = np.min([v for v in flatten(values) if v == v]) - (figsize[1])*0.16

    if ylim[1] != None:
        upper_bound = ylim[1]
    else: 
        upper_bound = np.max([v for v in flatten(values) if v == v]) + (figsize[1])*0.16
    

    fig, ax = plt.subplots(figsize=figsize)
    ax.set_ylim(lower_bound, upper_bound)
    if lines:
        if lines == 'one': 
            value = [np.max([j for j in [sublist[i] for sublist in values] if j == j]) for i in range(len(values[0]))]
            plt.vlines(x=my_range, ymin=lower_bound, ymax=value, color='k', alpha=1, linewidth=0.8)
        else: 
            for i, value in enumerate(values): 
                plt.vlines(x=my_range, ymin=lower_bound, ymax=value, color=colors[i], alpha=alpha_line, linewidth=bar_width)

    if dots: 
        for i, value in enumerate(values):     
            plt.plot(my_range, value, "o", markersize=bar_width + 0.5, color=colors[i], alpha=alpha_dot)

    if threshold_line: 
        plt.hlines(y=threshold_line, xmin=np.min(my_range), xmax=np.max(my_range), color=threshold_color, alpha=1, linewidth=0.8)
    
    ax.set_ylabel(ylabel, fontsize=15, fontweight='black', color = _colors[2])
    
    ax.set_xlabel(xlabel, fontsize=15, fontweight='black', color = _colors[2])
    ax.tick_params(axis='both', which='major', labelsize=12)
    ax.set_title(title, fontsize = 17,  color = 'k')
    if legend: 
        ax.legend(legend, loc = 'upper left', bbox_to_anchor=(0, -0.5))


    # change the style of the axis spines
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)

    ax.spines['left'].set_bounds((lower_bound, upper_bound))
    ax.spines['bottom'].set_bounds((1, len(my_range)))

    ax.spines['left'].set_position(('outward', 8))
    ax.spines['bottom'].set_position(('outward', 5))

    plt.xticks(my_range, labels, rotation=45, ha='right')

    if save: 
        plt.savefig(str(fname + '.pdf'), bbox_inches='tight')
    

@plt.rc_context({'font.family':'sans-serif', 'font.sans-serif': 'Helvetica','axes.linewidth': 0.8}) 
def horizontal_barchart(labels, 
                values, 
                title = '', 
                ylabel = '', 
                xlabel = '', 
                xlim = (None, None), 
                legend = None, 
                alpha_line = 0.6, 
                alpha_dot = 1, 
                bar_width = 5, 
                dots = True, 
                lines = True, 
                save = False, 
                fname = ''):
    """labels: labels on the y ticks
    values: list of lists with values to plot
    title: overall title
    ylabel = ylabel, 
    xlabel = xlabel, 
    alpha_line: alpha value of the lines 
    alpha_dot : alpha values of the dot on the line 
    dot: boolean: whether or not a dot is plotted
    bar_width: int: width of bar and dot"""
    
    my_range=list(range(1,len(labels)+1))

    fig, ax = plt.subplots(figsize=(12, len(labels)/4))
    

    # create for each value an horizontal line that starts at x = 0 with the length of the value
    
    if lines: 
        if lines == 'one': 
            value = [np.max([j for j in [sublist[i] for sublist in values] if j == j]) for i in range(len(values[0]))]
            plt.hlines(y=my_range, xmin=0, xmax=value, color='k', alpha=1, linewidth=0.8)
        else: 
            for i, value in enumerate(values): 
                plt.hlines(y=my_range, xmin=0, xmax=value, color=_colors[i], alpha=alpha_line, linewidth=bar_width)
    if dots: 
        for i, value in enumerate(values):    
            plt.plot(value, my_range, "o", markersize=bar_width, color=_colors[i], alpha=alpha_dot)

    # set labels
    ax.set_xlabel(xlabel, fontsize=15, color = _colors[3])
    ax.set_ylabel('')

    # set axis
    ax.tick_params(axis='both', which='major', labelsize=12)
    plt.yticks(my_range, labels)

    # add an horizonal label for the y axis 
    fig.text(0.05, 0.88, ylabel, fontsize=15,  color = _colors[3])

    # change the style of the axis spines
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.set_title(title, fontsize = 17,  color = 'k')
    if legend: 
        ax.legend(legend, loc = 'lower right')

    ax.spines['left'].set_bounds((1, len(labels)))
    # ax.set_xlim(0,25)

    ax.spines['left'].set_position(('outward', 8))
    ax.spines['bottom'].set_position(('outward', 5))
    if save: 
        plt.savefig(str(fname + '.pdf'), bbox_inches='tight')

# -------
# Scatter plot 
# -------
@plt.rc_context({'font.family':'sans-serif', 'font.sans-serif': 'Helvetica','axes.linewidth': 0.8}) 
def scatter_with_regression(xvalues, yvalues,
        ax = None,
        title = 'basic_scatter',
        ylabel = '', 
        xlabel = '', 
        size = (12,7),
        bins = None, 
        color = _colors[1], 
        save = False,
        fname = 'basic_scatter',
        return_plot = False): 
    """
    x, y list or array 
    """ 
    m, b = np.polyfit(xvalues, yvalues, 1)
    if ax:
        ax.plot(xvalues, yvalues, 'o', color = color)
        ax.plot(xvalues, m*xvalues + b, color = 'k')
        ax.set_xlabel(xlabel)
        ax.set_ylabel(ylabel) 
    
    else: 
    
        plt.figure(figsize = size)
        plt.plot(xvalues, yvalues, 'o', color = color)
        plt.plot(xvalues, m*xvalues + b, color = 'k')
        plt.xlabel(xlabel)
        plt.ylabel(ylabel)
    plt.show()

@plt.rc_context({'font.family':'sans-serif', 'font.sans-serif': 'Helvetica','axes.linewidth': 0.8}) 
def basic_scatter(xvalues, yvalues,
        ax = None,
        title = 'basic_scatter',
        ylabel = '', 
        xlabel = '', 
        size = (12,7),
        bins = None, 
        color = _colors[1], 
        save = False,
        fname = 'basic_scatter',
        regression = False): 
    if regression: 
        m, b = np.polyfit(xvalues, yvalues, 1)

    if ax: 
        ax.scatter(xvalues, yvalues, color = color)
        ax.set_xlabel(xlabel)
        ax.set_ylabel(ylabel)
        ax.set_title(title)
        if regression: 
            ax.plot(xvalues, m*xvalues + b, "--", color = _colors[3])

    else: 
        figure, ax = plt.subplots(figsize = size) 
        plt.scatter(xvalues, yvalues, color = color)
        plt.xlabel(xlabel)
        plt.ylabel(ylabel)
        plt.title(title)
        if regression: 
            plt.plot(xvalues, m*xvalues + b, "--", color = _colors[3])
    ax.spines['right'].set_visible(False)
    ax.spines['top'].set_visible(False)

    # ax.spines['left'].set_bounds((lower_bound, upper_bound))
    #my_range = range(0, max(yvalues))
    #ax.spines['bottom'].set_bounds((0, len(my_range)))

    ax.spines['left'].set_position(('outward', 8))
    ax.spines['bottom'].set_position(('outward', 8))

    if save: 
        print ('saving to %s' %str(fname + '.pdf'))
        plt.savefig(str(fname + '.pdf'), bbox_inches='tight')
    #plt.show()