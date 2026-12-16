FROM python:3.13.3-bookworm

EXPOSE 8000

RUN apt update
RUN apt install -y curl default-libmysqlclient-dev redis libpython3.11-dev
RUN curl -LsSf https://astral.sh/uv/install.sh | sh
ENV PATH="/root/.local/bin:$PATH"

COPY basic_project /workspaces/bblab_hla_typing_tool/basic_project
COPY src /workspaces/bblab_hla_typing_tool/src
COPY README.md /workspaces/bblab_hla_typing_tool
# This is just for the dynamic versioning:
COPY .git /workspaces/bblab_hla_typing_tool/.git
COPY pyproject.toml uv.lock /workspaces/bblab_hla_typing_tool/

WORKDIR /workspaces/bblab_hla_typing_tool

RUN uv sync --frozen
