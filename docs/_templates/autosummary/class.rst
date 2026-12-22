{{ objname | escape | underline }}

.. currentmodule:: {{ module }}

.. autoclass:: {{ objname }}
   :show-inheritance:
   {#- These data classes expose rich property descriptors in their
       numpydoc sections.  Suppress the duplicate Python-domain index entries
       emitted by inherited descriptors while keeping the rendered API text. #}
   {%- if fullname in [
         "thetaverse.core.Artifact",
         "thetaverse.core.ThetaData",
      ] %}
   :no-index:
   {%- endif %}
   {#- X is already described by the class docstring's Attributes section
       (numpydoc); the property of the same name would duplicate it. #}
   {%- if fullname in [
         "thetaverse.core.ThetaData",
         "thetaverse.core.MuThetaData",
         "thetaverse.data.ThetaData",
         "thetaverse.data.MuThetaData",
      ] %}
   :exclude-members: X
   {%- endif %}

   {% block methods %}
   {% if methods %}
   .. rubric:: Methods

   .. autosummary::
      :nosignatures:

   {% for item in methods %}
   {%- if item not in ['__init__'] and not item.startswith('_') %}
      ~{{ name }}.{{ item }}
   {% endif %}
   {%- endfor %}
   {% endif %}
   {% endblock %}

   {% block attributes %}
   {% if attributes %}
   .. rubric:: Attributes

   .. autosummary::
      :nosignatures:

   {% for item in attributes %}
   {%- if not item.startswith('_') %}
      ~{{ name }}.{{ item }}
   {% endif %}
   {%- endfor %}
   {% endif %}
   {% endblock %}
