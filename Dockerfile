FROM "python:3.13.3-bookworm"

EXPOSE 8000

RUN apt update
RUN apt install -y curl
RUN curl -LsSf https://astral.sh/uv/install.sh | sh
ENV PATH="/root/.local/bin:$PATH"

COPY . /workspaces/bblab_hla_typing_tool

WORKDIR /workspaces/bblab_hla_typing_tool

RUN uv sync --frozen
