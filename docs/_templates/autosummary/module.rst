{{ fullname | escape | underline }}

{#- thetaverse.pl.downstream's members each have their own stub page (they are
    listed individually on the pl API page), so the module page must not
    document them again. #}
.. automodule:: {{ fullname }}
   {%- if fullname == "thetaverse.pl.downstream" %}
   :exclude-members: plot_abundance_bar, plot_alpha_diversity, plot_cooccurrence_network, plot_distance_heatmap, plot_hurdle_components, plot_ordination, plot_volcano
   {%- elif fullname == "thetaverse.pl.publication" %}
   :exclude-members: PlotTheme
   {%- endif %}

   {% block attributes %}
   {%- if attributes %}
   .. rubric:: {{ _('Module Attributes') }}

   .. autosummary::
   {% for item in attributes %}
      {{ item }}
   {%- endfor %}
   {% endif %}
   {%- endblock %}

   {%- block functions %}
   {%- if functions %}
   .. rubric:: {{ _('Functions') }}

   .. autosummary::
   {% for item in functions %}
      {{ item }}
   {%- endfor %}
   {% endif %}
   {%- endblock %}

   {%- block classes %}
   {%- if classes %}
   .. rubric:: {{ _('Classes') }}

   .. autosummary::
   {% for item in classes %}
      {{ item }}
   {%- endfor %}
   {% endif %}
   {%- endblock %}

   {%- block exceptions %}
   {%- if exceptions %}
   .. rubric:: {{ _('Exceptions') }}

   .. autosummary::
   {% for item in exceptions %}
      {{ item }}
   {%- endfor %}
   {% endif %}
   {%- endblock %}

{%- block modules %}
{%- if modules %}
.. rubric:: Modules

.. autosummary::
   :toctree:
   :recursive:
{% for item in modules %}
   {{ item }}
{%- endfor %}
{% endif %}
{%- endblock %}
